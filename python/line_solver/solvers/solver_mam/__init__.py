"""
SolverMAM - Main matrix-analytic methods solver.

Implements 8 solution methods for queueing networks:
1. dec.source - Decomposition with MMAP arrivals (default)
2. dec.mmap - Service-scaled departures
3. dec.poisson - Poisson approximation
4. mna - Matrix-normalizing approximation (auto-selects open/closed)
5. ldqbd - Level-dependent QBD
8. fj - Fork-Join (percentile analysis)

Usage:
    solver = SolverMAM(network, method='default')
    solver.runAnalyzer()
    QN = solver.getAvgQLen()
    RN = solver.getAvgRespT()
"""

import os
import numpy as np
from ...constants import NodeType
import pandas as pd
import sys
import time
from typing import Any, Optional, Dict, List, Tuple
from dataclasses import dataclass, field, fields as dataclass_fields
from ...constants import default_verbose
from ...api.io.logging import LineError

from .algorithms import (
    MAMResult,
    DecSourceAlgorithm,
    DecMMAPAlgorithm,
    DecPoissonAlgorithm,
    DecSourceMMAPAlgorithm,
    MNAOpenAlgorithm,
    MNAClosedAlgorithm,
    LDQBDAlgorithm,
    ldqbd_is_closed_delay_queue,
    BgchainAlgorithm,
)
from .utils import (extract_mam_params, check_closed_network, is_fork_join_network,
                    extract_visit_counts)
from .fj.validator import fj_is_homogeneous
from .sync import SYNC_METHODS, mam_sync_applicable, solver_mam_sync
from .fj.solver import FJSolver
from ...api.sn.transforms import sn_get_residt_from_respt
from ...api.sn.getters import sn_get_arvr_from_tput
from ..base import NetworkSolver, feature_refusal_id, method_label, method_type
from ..avg_results import AvgResultsMixin
from ..config_validate import validate_options
from line_solver.api.io.errors import LineUnsupportedError, LineUnsupportedValueError


# The RCAT family, which moved to SolverAG. Kept here only to redirect a caller
# that still asks for one of these names.
_RCAT_METHODS = ('inap', 'inaprc', 'inapinf', 'exact')
_LAL_METHODS = ('finiteqbd', 'reachableqbd', 'infiniteqbd', 'jackson', 'parallelqbd', 'marked.thinning')

# the language features of a stochastic Petri net, which the iSPN analyzer
# (solver_mam_ispn) serves under 'default' and 'ispn'
_SPN_FEATURES = ('Place', 'Transition', 'Linkage', 'Enabling', 'Inhibiting', 'Timing', 'Firing',
                 'Storage')


def _has_place(sn) -> bool:
    nt = getattr(sn, 'nodetype', None)
    if nt is None:
        return False
    return bool(np.any(np.asarray(nt).ravel().astype(int) == int(NodeType.PLACE)))


def _ispn_refusal(sn, method) -> str:
    """Why the iSPN route cannot take this model under METHOD, or ''.

    'ispn' needs a Place model; a Place model under 'default' or 'ispn' must be a
    pure net (Place, Transition, Source, Sink). Any other method on a Place model
    is refused, since no queueing analyzer of SolverMAM reads a Place.
    Mirrors SolverMAM.supportsModelMethod in MATLAB."""
    hasplace = _has_place(sn)
    if method == 'ispn' and not hasplace:
        return ("The ispn method solves stochastic Petri nets and the model holds no Place "
                "node. Use the 'default' method of SolverMAM for a queueing network.")
    if not hasplace:
        return ''
    if method not in ('default', 'ispn'):
        return ("The %s method does not support Place nodes: on a stochastic Petri net "
                "SolverMAM offers only the 'ispn' method, which 'default' selects." % method)
    allowed = {int(NodeType.PLACE), int(NodeType.TRANSITION), int(NodeType.SOURCE), int(NodeType.SINK)}
    names = list(getattr(sn, 'nodenames', []))
    for ind, t in enumerate(np.asarray(sn.nodetype).ravel().astype(int)):
        if t not in allowed:
            return ("Node %s is neither a Place, a Transition, a Source nor a Sink; the ispn "
                    "method of SolverMAM solves pure stochastic Petri nets. Use SolverCTMC for a "
                    "mixed queueing and Petri net model." % (names[ind] if ind < len(names) else ind))
    return ''


def _refuse_place(sn, entry) -> None:
    """Refuse ENTRY on a stochastic Petri net model with LINE:unsupported:Place.

    The ispn route of SolverMAM returns steady-state averages only (QLen,
    Util, Tput per place and transition), so no state probability, response
    time distribution, transient or MAM result entry point can answer on a
    Place model. Mirrors solver_mam_ispn_refuse.m in MATLAB."""
    if _has_place(sn):
        raise LineUnsupportedError(
            'SolverMAM: %s has no stochastic Petri net analysis; the ispn method '
            'reports steady-state averages only' % entry,
            error_id='LINE:unsupported:Place')


def _has_signal_class(sn) -> bool:
    """True when the model declares at least one G-network signal class."""
    issignal = getattr(sn, 'issignal', None)
    if issignal is None:
        return False
    issignal = np.asarray(issignal, dtype=float)
    return issignal.size > 0 and bool(np.any(issignal > 0))


def _has_setup_station(sn) -> bool:
    """True when some station declares a setup/delay-off server (``sn.hassetup``).

    Setup/delay-off is read by the dec.source decomposition and, since 2026-09,
    by LDQBD through ``qbd_setupdelayoff_closed``. The bgchain and mna analyzers
    still DROP it, so the default dispatch must not hand them such a model: they
    would return the always-warm answer and nothing would say so. The LDQBD
    branch does not consult this predicate, because
    ``ldqbd_is_closed_delay_queue`` admits exactly the regime that analysis
    covers and refuses the rest. Mirrors ``hasSetup`` in the MATLAB
    solver_mam_analyzer.
    """
    hassetup = getattr(sn, 'hassetup', None)
    if hassetup is None:
        return False
    arr = np.asarray(hassetup, dtype=float).ravel()
    return arr.size > 0 and bool(np.any(arr > 0))


def _has_nontrivial_lld(sn) -> bool:
    """True when some station declares a load-dependent scaling other than alpha == 1."""
    lld = getattr(sn, 'lldscaling', None)
    if lld is None:
        return False
    lld = np.asarray(lld, dtype=float)
    return lld.size > 0 and bool(np.any(lld != 1.0))


def mam_retrial_applicable(sn):
    """Can the 'retrial' method answer this model? Returns (bool, reason).

    THE RULE IS A "MUST BE PRESENT" ONE, which is why it cannot live in a
    feature set: a feature set says "I accept this construct", so it can refuse
    a model for HAVING something and never for LACKING it. solver_mam_retrial
    needs an impatience configuration to analyze -- either the BMAP/PH/N/N
    bufferless retrial topology of Dudin et al. (Mathematics 13(9), 2025) or a
    reneging patience law for the MAP/M/s+G analysis of Gursoy, Mehr and Akar
    -- and a model carrying neither is not a smaller retrial model, it is a
    different one.

    ONE PREDICATE, TWO CALLERS: ``supportsModelMethod`` asks it so the method is
    not offered by findSolver or SolverAUTO on a model it cannot answer, and
    ``_solve_retrial_reneging`` asks it so a caller naming 'retrial' by hand
    gets the identical sentence, which is also the one the api-level
    ``solver_mam_retrial`` raises on its own.
    """
    from ...api.qsys.retrial import qsys_is_retrial, declares_reneging, detect_reneging_topology
    is_retrial, ret_info = qsys_is_retrial(sn)
    is_reneging, ren_info = detect_reneging_topology(sn)
    if is_retrial or is_reneging:
        return True, ''
    # Each predicate reports WHICH requirement the model missed; the reneging one
    # wins when a patience is declared (MATLAB mam_retrial_applicable).
    detail = ''
    if declares_reneging(sn) and getattr(ren_info, 'error_msg', ''):
        detail = ' ' + ren_info.error_msg
    elif getattr(ret_info, 'error_msg', ''):
        detail = ' ' + ret_info.error_msg
    # The wording is solver_mam_retrial's own, so the gate and the run agree.
    return False, 'No valid impatience configuration detected (retrial or reneging).' + detail


def mam_mna_applicable(sn):
    """Can the 'mna' method answer this model? Returns (bool, reason).

    Port of matlab/src/solvers/MAM/mam_mna_applicable.m. These are the
    CORRECTNESS rules of solver_mna_open and solver_mna_closed, the ones a
    by-name request must clear. ``SolverMAM._mna_applies`` adds PREFERENCES on
    top (a multiserver PS station, a multiclass FCFS station), which are about
    accuracy and cost and must NOT refuse a caller who named mna.

    Until 2026-09-17 python carried only the round-robin clause, inline in
    supportsModelMethod, and that clause was DEAD: it read
    ``int(RoutingStrategy.RROBIN)`` off a plain `Enum`, which raises TypeError,
    and SolverAUTO's gate walk reports a raising gate as "not runnable". So
    findSolver offered 'mna' on NO model at all, and the two rules below that
    the round-robin clause does not cover were never reached: a HOL station
    came back with an all-zero queue-length table and a fork-join model raised
    OverflowError inside the sweep.

    ONE PREDICATE, TWO CALLERS: ``supportsModelMethod``, so the method is not
    offered by findSolver or SolverAUTO on a model it cannot answer, and
    ``SolverMAM._mna_applies``, which layers its preferences on this answer.
    """
    from ...api.sn.predicates import (sn_is_open_model, sn_is_closed_model,
                                      sn_has_fork_join)
    from ...constants import GlobalConstants, RoutingStrategy

    is_open = sn_is_open_model(sn)
    is_closed = sn_is_closed_model(sn)
    if not is_open and not is_closed:
        return False, 'The mna method does not support mixed open/closed models.'

    routing = getattr(sn, 'routing', None)
    if not is_open and routing is not None \
            and np.any(np.asarray(routing) == int(RoutingStrategy.RROBIN)):
        # the deterministic split is carried by the open traffic equations
        # only; mna_closed has no counterpart
        return False, 'The mna method supports round-robin routing in open models only.'

    # MATLAB's predicate asks sn_has_fork_join (i.e. sn.fj) and its analyzers
    # switch on sn.nodetype; python needs BOTH, because _refresh_fork_joins
    # fills sn.fj from the Join's explicit `joinOf` binding only, so a Join
    # built without one leaves sn.fj all-false on a model that plainly forks.
    # The nodetype arm is the one the sweep itself raises on, so gate and run
    # give the same answer.
    nodetype = getattr(sn, 'nodetype', None)
    has_fork_node = nodetype is not None and any(
        getattr(nt, 'name', None) in ('FORK', 'JOIN')
        for nt in np.asarray(nodetype, dtype=object).ravel())
    if sn_has_fork_join(sn) or has_fork_node:
        return False, ('The mna method does not support fork-join (Fork nodes not '
                       'supported yet by the QNA sweep). Use the dec.source method.')

    if is_closed and int(sn.nchains) != int(sn.nclasses):
        return False, ('The mna method supports a closed model only when every chain '
                       'holds one class (this model has %d classes in %d chains): '
                       'solver_mna_closed indexes the throughput by chain and the '
                       'population by class. Use the dec.source method.'
                       % (int(sn.nclasses), int(sn.nchains)))

    sched = sn.sched if sn.sched else {}
    for ist in range(int(sn.nstations)):
        s = sched.get(ist) if isinstance(sched, dict) else sched[ist]
        sname = getattr(s, 'name', None)
        if sname not in ('INF', 'PS', 'FCFS', 'EXT'):
            return False, ('The mna method does not support the %s scheduling strategy '
                           'at station %d: the flow sweep updates INF, PS and FCFS '
                           'stations only and would report a zero queue length there. '
                           'Use the dec.source method.' % (sname, ist + 1))

    # A self-looping closed class (confined to a single non-INF station) has no
    # inter-station flow to decompose; see _kb/06-solver-catalog.md for rationale
    V = extract_visit_counts(sn)
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    for k in range(int(sn.nclasses)):
        if not np.isfinite(njobs[k]):
            continue
        vis = np.flatnonzero(V[:, k] > GlobalConstants.FineTol)
        if vis.size == 1:
            s = sched.get(int(vis[0])) if isinstance(sched, dict) else sched[int(vis[0])]
            if getattr(s, 'name', None) not in ('INF', 'EXT'):
                return False, ('The mna method does not support self-looping classes '
                               '(class %d is confined to station %d with no '
                               'inter-station flow to decompose). Use the dec.source '
                               'method.' % (k + 1, int(vis[0]) + 1))

    return True, ''


def mam_default_ld_refusal(sn, method):
    """Why 'default' cannot honour a load-dependent model, or None (MATLAB SolverMAM.supportsModelMethod).

    The default method sends only a single-class closed Delay+Queue to the level-dependent QBD; anything else goes
    to the dec.source decomposition, which never reads sn.lldscaling and solves every level at the nominal rate: an
    open queue with alpha = [1, 2, 3] came back with QLen 1e8 instead of the M/M/3 value 1.045.
    """
    if str(method).lower() != 'default' or not _has_nontrivial_lld(sn):
        return None
    if ldqbd_is_closed_delay_queue(sn) and not _has_setup_station(sn):
        return None
    return ("This model uses load-dependent service rates outside the single-class closed Delay+Queue shape that "
            "the default method routes to the level-dependent QBD (solver_mam_ldqbd); the dec.source decomposition "
            "it would otherwise use does not read the scaling and would solve every level at the nominal rate. "
            "Call method 'ldqbd' directly, which refuses by name if the shape still does not fit.")


def mam_default_reneging_refusal(sn, method):
    """Why 'default' cannot honour a reneging patience, or None (MATLAB SolverMAM.supportsModelMethod).

    Reneging reaches 'default' through the MAP/M/s+G analyzer and nowhere else: dec.source would serve the
    patience as if it were absent. Same predicate the analyzer decides on.
    """
    from ...api.qsys.retrial import declares_reneging, detect_reneging_topology
    # declared, not readable: a non-Markovian patience is refused by name, never ignored
    if str(method).lower() != 'default' or not declares_reneging(sn):
        return None
    ok, info = detect_reneging_topology(sn)
    if ok:
        return None
    return ("This model declares a reneging patience outside the MAP/M/s+G shape (one Source, one FCFS Queue "
            "with exponential service, one open class) that the default method solves through the reneging "
            "analyzer; dec.source would ignore the patience. %s Use SolverCTMC, SolverSSA, SolverJMT or "
            "SolverLDES." % getattr(info, 'error_msg', ''))


def mam_bulk_service_refusal(sn):
    """Why MAM cannot answer a model with a bulk (BMAP) service, or ''.

    A BMAP service process is a BULK SERVER: one firing completes up to b jobs.
    No MAM analyzer reads the batch blocks; every route took the BMAP as the
    MAP of its firing epochs, one job per firing, and answered a different,
    saturated queue (QLen inf at a stable station). ONE PREDICATE, TWO CALLERS:
    supportsModelMethod reports it and runAnalyzer raises it.
    """
    from ...constants import ProcessType
    procid = getattr(sn, 'procid', None)
    if procid is None:
        return ''
    bulk = {int(ProcessType.BMAP.value)}
    if hasattr(ProcessType, 'BMMAPT'):
        bulk.add(int(ProcessType.BMMAPT.value))
    for i in range(int(sn.nstations)):
        if getattr(sn.sched[i], 'name', '') == 'EXT':
            continue
        for r in range(int(sn.nclasses)):
            pid = np.asarray(procid)[i, r]
            if int(getattr(pid, 'value', pid)) in bulk:
                return ('Station %s serves class %s with a batch (BMAP) process, i.e. a bulk '
                        'server whose firing completes several jobs. SolverMAM has no bulk-server '
                        'analysis and would read it as a one-job-per-firing MAP. Use SolverLDES.'
                        % (sn.nodenames[int(sn.stationToNode[i])], sn.classnames[r]))
    return ''


def mam_batch_source_refusal(sn, method):
    """Why MAM cannot answer a model whose Source emits BMAP batches, or ''.

    Only the BMAP/PH/N/N retrial analyzer reads the batch blocks D_1..D_B of a
    source BMAP; every other route takes {D0, D1_total} as the MAP of the batch
    epochs and counts one job per batch (Tput 0.6 for a 1.02 jobs/s source).
    ONE PREDICATE, TWO CALLERS: supportsModelMethod reports it and runAnalyzer
    raises it (MATLAB SolverMAM.supportsModelMethod).
    """
    from ...constants import ProcessType, SchedStrategy
    procid = getattr(sn, 'procid', None)
    if procid is None:
        return ''
    bulk = {int(ProcessType.BMAP.value)}
    if hasattr(ProcessType, 'BMMAPT'):
        bulk.add(int(ProcessType.BMMAPT.value))
    ext = int(SchedStrategy.EXT.value)
    for i in range(int(sn.nstations)):
        s = sn.sched[i]
        if not (getattr(s, 'name', '') == 'EXT' or int(getattr(s, 'value', s)) == ext):
            continue
        for r in range(int(sn.nclasses)):
            pid = np.asarray(procid)[i, r]
            if int(getattr(pid, 'value', pid)) not in bulk:
                continue
            proc = sn.proc[i][r] if sn.proc is not None else None
            if not isinstance(proc, (list, tuple)) or len(proc) <= 3:
                continue  # batch size 1: a plain MAP
            if method in ('default', 'dec.source', 'retrial'):
                from ...api.qsys.retrial import qsys_is_retrial
                rproc = getattr(sn, 'retrialProc', None)
                has_retrial = rproc is not None and any(
                    x is not None for row in rproc for x in row)
                if has_retrial and qsys_is_retrial(sn)[0]:
                    return ''
            return ('Source %s emits class %s as batches (BMAP). SolverMAM reads the batch '
                    'blocks only on the BMAP/PH/N/N retrial route; elsewhere it would count '
                    "one job per batch. Use SolverMVA (M^X/G/1, 'mxg1'), SolverLDES, or SolverJMT."
                    % (sn.nodenames[int(sn.stationToNode[i])], sn.classnames[r]))
    return ''


def mam_retrial_outside_shape_refusal(sn, method):
    """Why 'default'/'dec.source' cannot answer a model with a retrial orbit, or ''.

    A retrial orbit reaches those methods only through the BMAP/PH/N/N shape that
    routes them to the retrial analyzer; outside it dec.source reads no
    sn.retrial* field and would answer with the refused jobs lost. ONE
    PREDICATE, TWO CALLERS: supportsModelMethod reports it and runAnalyzer
    raises it (MATLAB SolverMAM.supportsModelMethod).
    """
    if method not in ('default', 'dec.source'):
        return ''
    rproc = getattr(sn, 'retrialProc', None)
    if rproc is None or not any(x is not None for row in rproc for x in row):
        return ''
    from ...api.qsys.retrial import qsys_is_retrial
    is_shape, ret_info = qsys_is_retrial(sn)
    if is_shape:
        return ''
    return ('This model declares a retrial orbit outside the BMAP/PH/N/N bufferless shape (one '
            'open class, one bufferless Queue with a RETRIAL drop rule, exponential retrial and '
            'orbit abandonment, unlimited attempts) that the %s method solves through the '
            'retrial analyzer; dec.source would ignore the orbit. %s Use SolverLDES for any retrial '
            'law, or SolverCTMC/SolverSSA for an exponential retrial delay with unlimited attempts '
            'and no orbit abandonment.' % (method, getattr(ret_info, 'error_msg', '') or ''))


def mam_buffer_refusal(sn):
    """Why no MAM method can answer a model whose finite buffer a CLOSED class
    can fill, or '' when every binding buffer is reached by open classes only.

    A MAM analyzer represents a finite buffer as a LOSS buffer: the basic
    analyzer solves an M/M/c/K or an MMAP[K]/G/1/K, and the decomposition and
    open network-analysis routes truncate and renormalize the same way. That is
    the right model for an OPEN class, whose refused arrival is lost. A closed
    job that finds no room BLOCKS instead, and no MAM analyzer blocks: the loss
    formulas answer a different system, and the closed routes of 'default'
    (ldqbd, bgchain, the closed arm of mna) read no sn.cap or sn.classcap at
    all. So the pair is refused rather than answered.

    ONE PREDICATE, TWO CALLERS: ``supportsModelMethod`` reports it and
    ``runAnalyzer`` raises it, so a caller gets one answer whichever it meets
    first. Only a buffer that can BIND counts, which is what sn_get_buffer_size
    decides: refresh_capacity derives a finite classcap (the chain population)
    at every station of every closed model, so a plain finiteness test would
    refuse every closed model. A Cache builds its own capped retrieval queues
    and is exempt, as in sn_has_blocking. Port of MATLAB mam_buffer_refusal.
    """
    from ...api.me.solver_nc_mem import sn_get_buffer_size
    from ...api.sn.network_struct import NodeType
    nodetype = getattr(sn, 'nodetype', None)
    if nodetype is not None and any(int(t) == int(NodeType.CACHE) for t in nodetype):
        return ''
    classcap = getattr(sn, 'classcap', None)
    if classcap is None:
        return ''
    classcap = np.atleast_2d(np.asarray(classcap, dtype=float))
    if classcap.size == 0:
        return ''
    closed = np.isfinite(np.asarray(sn.njobs, dtype=float).ravel())
    for ist in range(int(sn.nstations)):
        if not np.isfinite(sn_get_buffer_size(sn, ist)):
            continue
        if ist >= classcap.shape[0]:
            continue
        served = classcap[ist, :] > 0
        n = min(served.size, closed.size)
        idx = [r for r in range(n) if closed[r] and served[r]]
        if not idx:
            continue
        r = idx[0]
        return ('Station %s carries a finite capacity that binds for the closed class %s. '
                'SolverMAM represents a finite buffer as a LOSS buffer (M/M/c/K, '
                'MMAP[K]/G/1/K, truncate-and-renormalize), which is the open-class model: a '
                'closed job that finds no room blocks instead, and no MAM analyzer blocks, '
                'while the closed routes of the default method (ldqbd, bgchain, mna) read no '
                'capacity at all. Use SolverCTMC, SolverSSA or SolverLDES, or SolverMVA with '
                "method 'sqd' for blocking after service."
                % (sn.nodenames[int(sn.stationToNode[ist])], sn.classnames[r]))
    return ''


@dataclass
class SolverMAMOptions:
    """Options for SolverMAM.

    Attributes:
        method: Algorithm to use (default, dec.source, mna, ldqbd, bgchain)
        tol: Convergence tolerance
        max_iter: Maximum iterations
        space_max: Maximum MMAP state space size
        verbose: Print debug information
    """
    method: str = 'default'
    tol: float = 1e-4
    max_iter: int = 100
    space_max: int = 1000
    # Per-method knobs, the twin of MATLAB options.config and the JAR
    # options.config map: 'bgaggr' and 'bgstates_max' size the background chain
    # of bgchain, 'space_max'/'qbdphases_max' bound its MMAP superposition and
    # its QBD. Read through options.config.get(...) by the algorithms, so an
    # absent key keeps that algorithm's own default.
    config: Dict[str, Any] = field(default_factory=dict)
    verbose: bool = field(default_factory=default_verbose)
    timeout: float = float('inf')  # Wall-clock time budget in seconds (inf = no budget)
    lang: str = field(default_factory=lambda: os.environ.get('LINE_SOLVER_LANG', 'python'))  # env LINE_SOLVER_LANG overrides; 'python' (native), 'java' (jline.jar via JSON) or 'cpp' (line-cli via JSON)
    # Arithmetic backend, lang='cpp' ONLY: 'double' (default), 'exact' or
    # 'real:<digits>'. Meaningless for the other langs, which are IEEE double
    # throughout, so line-cli is invoked without --arith unless the caller sets it.
    # The C++ MAM analyzer fits phase-type representations, so it refuses anything
    # but double: 'exact' is rejected by name rather than narrowed.
    arith: Optional[str] = None
    lal_max_phases: int = 64
    lal_max_states: int = 50000
    lal_level_agent: Optional[str] = None
    lal_traffic_method: str = 'auto'
    lal_compress_method: str = 'exponential'
    lal_fit_time: float = 1.0
    lal_fit_tolerance: float = 0.05


class SolverMAM(AvgResultsMixin, NetworkSolver):
    """Native Python solver for matrix-analytic methods.

    Solves queueing networks using decomposition, MNA, RCAT, and related methods.
    """

    # Available methods and their algorithm classes
    ALGORITHMS = {
        'dec.source': DecSourceAlgorithm,
        'dec.mmap': DecMMAPAlgorithm,
        'dec.poisson': DecPoissonAlgorithm,
        'dec.source.mmap': DecSourceMMAPAlgorithm,
        'mna': None,  # Auto-select based on network type
        'mna_open': MNAOpenAlgorithm,
        'mna_closed': MNAClosedAlgorithm,
        'ldqbd': LDQBDAlgorithm,
        'bgchain': BgchainAlgorithm,
    }

    def __init__(self, network, method: str = 'default', options: Optional[SolverMAMOptions] = None, **kwargs):
        """Initialize SolverMAM.

        Args:
            network: Network model (must be compiled to NetworkStruct)
            method: Solution method ('default', 'dec.source', 'mna', etc.)
            options: SolverMAMOptions instance
            **kwargs: Additional parameters (verbose, seed, etc.) for compatibility
        """
        self.network = network
        # The shared feature gate in NetworkSolver, and the solver console,
        # both read self.model (as CTMC, MVA, NC and FLD do). Without this
        # alias the gate never runs and the console reports '(unnamed)'.
        self.model = network
        from ...lal.builder import Composition
        self._lal_composition = isinstance(network, Composition)
        self._lal_signature = None
        self._lal_lowering_reason = None
        if self._lal_composition and network._embedded:
            # embedded LINE networks are lowered to the level and source agents
            # the LAL methods recognize (lal/mam_lowering.py); a network outside
            # that structure is refused by supportsModelMethod
            from ...lal.mam_lowering import lower
            self._lal_original = network
            try:
                self.model = lower(network)
            except LineUnsupportedError as exc:
                self._lal_lowering_reason = str(exc)
        self.sn = None if self._lal_composition else self._get_network_struct(network)
        # Store seed if provided (for compatibility, though MAM is analytical)
        self._seed = kwargs.get('seed', None)

        if options is None:
            options = SolverMAMOptions(method=method)
        else:
            if method != 'default':
                options.method = method

        # Every keyword naming a SolverMAMOptions field is applied, config= included: it used to be
        # read for verbose and lang alone, so config={'bgaggr': 2} or tol=... was dropped SILENTLY.
        _fields = {f.name for f in dataclass_fields(SolverMAMOptions)}
        if self._lal_composition:
            # timespan/cutoff feed only the SolverENV state-vector backend of a
            # Network; no LAL lowering reads them, so refuse them here rather
            # than accept them and fail at the first analysis call.
            unknown = set(kwargs) - _fields
            if unknown:
                raise LineUnsupportedError('Unsupported LAL MAM option(s): ' + ', '.join(sorted(unknown)),
                                           error_id='LINE:unsupported:Option')
        for key, value in kwargs.items():
            if key in _fields and key != 'method':
                setattr(options, key, dict(value) if isinstance(value, dict) else value)
        # Carry timespan/cutoff (used by the SolverENV state-vector analyzer's
        # MAM/LDQBD backend; harmless for the standard MAM path).
        if 'timespan' in kwargs:
            options.timespan = kwargs['timespan']
        if 'cutoff' in kwargs:
            options.cutoff = kwargs['cutoff']

        self.options = options
        validate_options(self.options, 'MAM')
        self.result = None
        self.runtime = 0.0

    def reset(self):
        """Reset the solver to force recomputation on next getAvg call."""
        self._clearResultStores()
        # Re-read network struct since model may have been updated by LN iteration
        self._lal_signature = None
        self.sn = None if self._lal_composition else self._get_network_struct(self.network)

    def getName(self) -> str:
        """Get the name of this solver."""
        return "MAM"

    get_name = getName

    def _get_network_struct(self, model):
        """Get NetworkStruct from model using priority-based extraction."""
        sn = None

        # Priority 1: Native model with _sn attribute
        if hasattr(model, '_sn') and model._sn is not None:
            sn = model._sn
        # Priority 2: Native model with refresh_struct()
        elif hasattr(model, 'refresh_struct'):
            model.refresh_struct()
            if hasattr(model, '_sn') and model._sn is not None:
                sn = model._sn
        # Priority 3: Native model with snake-case get_struct() (no wrapper
        # bridge — native solvers reject JAR-wrapper models, keeping python/
        # free of any JAR/JVM coupling).
        elif hasattr(model, 'get_struct'):
            sn = model.get_struct()
        # Priority 4: Model that is already a struct
        elif hasattr(model, 'nclasses') and hasattr(model, 'nstations'):
            sn = model

        if sn is None:
            raise ValueError("Cannot extract network structure from model")

        # Check for SetupTask params in model.attribute (set by SolverLN)
        # and propagate to sn.hassetup and sn.nodeparam
        if hasattr(model, 'attribute') and model.attribute is not None:
            attr = model.attribute
            if hasattr(attr, 'get'):
                func_params = attr.get('functionParams', None)
            elif isinstance(attr, dict):
                func_params = attr.get('functionParams', None)
            else:
                func_params = getattr(attr, 'functionParams', None)

            if func_params is not None:
                # Set hassetup for the server station
                server_idx_1based = func_params.get('serverIdx', 1)
                # Convert to 0-indexed station index
                # serverIdx is the node index in the layer model (1-indexed)
                # In a layer model with Clients (idx=1) and Server (idx=2), the station indices are:
                # - Station 0: Clients (Delay)
                # - Station 1: Server (Queue)
                server_station_idx = server_idx_1based - 1

                # Initialize hassetup if not present
                if not hasattr(sn, 'hassetup') or sn.hassetup is None:
                    sn.hassetup = np.zeros(sn.nstations)
                elif len(sn.hassetup) < sn.nstations:
                    sn.hassetup = np.zeros(sn.nstations)

                if server_station_idx < len(sn.hassetup):
                    sn.hassetup[server_station_idx] = 1

                # Set nodeparam for the server station
                if not hasattr(sn, 'nodeparam') or sn.nodeparam is None:
                    sn.nodeparam = {}

                sn.nodeparam[server_station_idx] = func_params

        return sn

    def runAnalyzer(self) -> 'SolverMAM':
        """Run the analyzer with selected method.

        Returns:
            self (for method chaining)
        """
        if self._lal_composition:
            from .lal_qbd import solve_composition
            if self.options.lang != 'python':
                raise LineUnsupportedError('LAL MAM requires lang="python".', error_id='LINE:unsupported:Language')
            ok, reason = self.supportsModelMethod(self.options.method)
            if not ok:
                raise LineUnsupportedError(reason, error_id='LINE:unsupported:Method')
            if self.options.config or self.options.arith is not None or hasattr(self.options, 'timespan') or hasattr(self.options, 'cutoff'):
                raise LineUnsupportedError('Finite QBD does not support config, arith, timespan or cutoff options.',
                                           error_id='LINE:unsupported:Option')
            if self.options.timeout != float('inf'):
                raise LineUnsupportedError('LAL MAM does not implement a timeout option.', error_id='LINE:unsupported:Option')
            if (not np.isfinite(self.options.tol) or self.options.tol <= 0 or
                    not isinstance(self.options.max_iter, int) or isinstance(self.options.max_iter, bool) or
                    self.options.max_iter <= 0):
                raise ValueError('LAL MAM tol and max_iter must be finite and positive')
            start = time.time()
            snapshot = self.model._model()
            signature = (repr(snapshot), bool(getattr(self.model, 'source_truncated', False)), repr(self.options))
            unbounded = [a for a in snapshot.agents.values() if a.unbounded_queue]
            has_unbounded = bool(unbounded)
            traffic_method = self.options.lal_traffic_method
            fallback_reason = None
            reachable_result = None
            use_network = len(unbounded) > 1 or self.options.method in ('jackson', 'dec.source', 'parallelqbd', 'marked.thinning')
            jackson_match = None
            map_match = None
            parallel_match = None
            if use_network:
                from .lal_jackson import recognize as recognize_jackson
                from .lal_map_network import recognize as recognize_map
                from .lal_parallel_qbd import recognize as recognize_parallel
                jackson_match, _ = recognize_jackson(snapshot)
                map_match, _ = recognize_map(snapshot)
                parallel_match, _ = recognize_parallel(snapshot)
            if use_network and (self.options.method == 'jackson' or
                                (self.options.method == 'default' and jackson_match is not None)):
                from .lal_jackson import solve_composition as solve_jackson
                reachable_result = solve_jackson(self.model, max_states=self.options.lal_max_states)
            elif use_network and (self.options.method == 'parallelqbd' or
                                  (self.options.method == 'default' and parallel_match is not None and
                                   self.options.lal_traffic_method in ('auto', 'exact'))):
                from .lal_parallel_qbd import solve_composition as solve_parallel
                try:
                    reachable_result = solve_parallel(self.model, max_phases=self.options.lal_max_phases,
                                                       max_states=self.options.lal_max_states,
                                                       max_iter=self.options.max_iter, tol=self.options.tol)
                except LineUnsupportedError as exc:
                    if self.options.method != 'default' or exc.identifier != 'LINE:unsupported:StateSpace':
                        raise
                    from .lal_map_network import recognize as recognize_map
                    split_match, _ = recognize_map(snapshot, allow_split=True)
                    if split_match is None:
                        raise
                    if map_match is not None:
                        from .lal_map_network import solve_composition as solve_fallback
                    else:
                        from .lal_marked_network import solve_composition as solve_fallback
                    fallback_reason = f'Exact parallel QBD exceeded a resource limit: {exc}'
                    reachable_result = solve_fallback(self.model, tol=self.options.tol, max_iter=self.options.max_iter,
                                                       verbose=self.options.verbose, max_phases=self.options.lal_max_phases,
                                                       traffic_method=self.options.lal_traffic_method,
                                                       compress_method=self.options.lal_compress_method,
                                                       fit_time=self.options.lal_fit_time,
                                                       fit_tolerance=self.options.lal_fit_tolerance)
            elif use_network and (self.options.method == 'marked.thinning' or
                                  (self.options.method == 'default' and map_match is None)):
                from .lal_marked_network import solve_composition as solve_marked
                reachable_result = solve_marked(self.model, tol=self.options.tol, max_iter=self.options.max_iter,
                                                verbose=self.options.verbose, max_phases=self.options.lal_max_phases,
                                                traffic_method=self.options.lal_traffic_method,
                                                compress_method=self.options.lal_compress_method,
                                                fit_time=self.options.lal_fit_time,
                                                fit_tolerance=self.options.lal_fit_tolerance)
            elif use_network:
                from .lal_map_network import solve_composition as solve_map_network
                reachable_result = solve_map_network(self.model, tol=self.options.tol,
                                                      max_iter=self.options.max_iter,
                                                      verbose=self.options.verbose,
                                                      max_phases=self.options.lal_max_phases,
                                                      traffic_method=self.options.lal_traffic_method,
                                                      compress_method=self.options.lal_compress_method,
                                                      fit_time=self.options.lal_fit_time,
                                                      fit_tolerance=self.options.lal_fit_tolerance)
            elif not has_unbounded and self.options.method == 'reachableqbd':
                from .lal_reachable_qbd import solve_composition as solve_reachable
                reachable_result = solve_reachable(self.model, max_phases=self.options.lal_max_phases,
                                                    max_states=self.options.lal_max_states,
                                                    level_name=self.options.lal_level_agent)
            elif traffic_method == 'auto':
                if has_unbounded:
                    level = unbounded[0]
                else:
                    from .lal_qbd import structure
                    level, _ = structure(snapshot, 10**100, 10**100, self.options.lal_level_agent)
                phase_count = int(np.prod([len(a.states) for a in snapshot.agents.values() if a.name != level.name], dtype=object))
                if phase_count > self.options.lal_max_phases or phase_count * len(level.states) > self.options.lal_max_states:
                    fallback_reason = (f'Exact QBD requires {phase_count} phases and '
                                       f'{phase_count * len(level.states)} boundary states, exceeding configured limits.')
                    if not has_unbounded:
                        from .lal_reachable_qbd import solve_composition as solve_reachable
                        try:
                            reachable_result = solve_reachable(self.model, max_phases=self.options.lal_max_phases,
                                                                max_states=self.options.lal_max_states,
                                                                level_name=self.options.lal_level_agent)
                        except LineUnsupportedError as exc:
                            if exc.identifier != 'LINE:unsupported:StateSpace':
                                raise
                    if reachable_result is None:
                        traffic_method = 'interpos' if len(snapshot.agents) > 2 else 'compress'
                else:
                    traffic_method = 'exact'
            if reachable_result is not None:
                self.result = reachable_result
            elif has_unbounded and traffic_method == 'exact':
                from .lal_infinite_qbd import solve_composition as solve_infinite
                self.result = solve_infinite(self.model, max_phases=self.options.lal_max_phases,
                                             max_states=self.options.lal_max_states,
                                             level_name=self.options.lal_level_agent,
                                             max_iter=self.options.max_iter, tol=self.options.tol)
            elif traffic_method == 'exact':
                try:
                    self.result = solve_composition(self.model, max_phases=self.options.lal_max_phases,
                                                    max_states=self.options.lal_max_states,
                                                    level_name=self.options.lal_level_agent)
                except LineUnsupportedError as exc:
                    if (self.options.method != 'default' or
                            ('unique closed class' not in str(exc) and exc.identifier != 'LINE:unsupported:Numerical')):
                        raise
                    from .lal_reachable_qbd import solve_composition as solve_reachable
                    self.result = solve_reachable(self.model, max_phases=self.options.lal_max_phases,
                                                  max_states=self.options.lal_max_states,
                                                  level_name=self.options.lal_level_agent)
                    fallback_reason = f'Cartesian QBD could not be used ({exc}); restricted to initial reachability.'
            else:
                from .lal_traffic import solve_reduced
                if has_unbounded:
                    level = next(a for a in self.model._model().agents.values() if a.unbounded_queue)
                else:
                    from .lal_qbd import structure
                    level, _ = structure(self.model._model(), 10**100, 10**100, self.options.lal_level_agent)
                self.result = solve_reduced(self.model, level_name=level.name,
                                            method=traffic_method,
                                            compress_method=self.options.lal_compress_method,
                                            fit_time=self.options.lal_fit_time,
                                            fit_tolerance=self.options.lal_fit_tolerance,
                                            max_phases=self.options.lal_max_phases,
                                            max_states=self.options.lal_max_states,
                                            max_iter=self.options.max_iter, tol=self.options.tol)
            fallback_reason = fallback_reason or getattr(self.result, 'fallback_reason', None)
            self.result.fallback_reason = fallback_reason
            if fallback_reason is not None:
                if self.result.traffic is not None:
                    self.result.traffic['fallback_reason'] = fallback_reason
                self.result.state_table.attrs['fallback_reason'] = fallback_reason
                self.result.action_table.attrs['fallback_reason'] = fallback_reason
                if hasattr(self.result, 'queue_measures'):
                    self.result.queue_measures.attrs['fallback_reason'] = fallback_reason
            if getattr(self.model, '_lal_lowered', False):
                # some recognizers name rows agent.action; a lowered model reads
                # them as LINE node events (Q.DEP[Jobs]); getQueueTable keeps
                # the per-route rows it needs in raw_action_table
                from ...lal.mam_lowering import action_label_map, relabel_action_table
                self.result.raw_action_table = self.result.action_table
                self.result.action_table = relabel_action_table(self.result.action_table,
                                                                action_label_map(self.model))
            self.runtime = time.time() - start
            if signature != (repr(self.model._model()), bool(getattr(self.model, 'source_truncated', False)), repr(self.options)):
                self.result = None
                raise LineUnsupportedError('The LAL model or solver options changed during MAM analysis; retry with a stable snapshot.',
                                           error_id='LINE:unsupported:Model')
            self._lal_signature = signature
            return self
        if getattr(self.options, 'method', 'default') in _LAL_METHODS:
            raise LineUnsupportedError('This MAM method requires a LAL Composition.', error_id='LINE:unsupported:Method')
        # Opt-in delegation to the canonical JAR (mirrors MATLAB options.lang='java').
        # Populates the native result container from jline.jar so every getter
        # (tables, matrices, chain/node/scalar metrics) returns JAR-derived values.
        # Imported lazily so a JVM-free install never touches this path.
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import populate_java_result
            populate_java_result(self)
            return self
        # see _kb/06-solver-catalog.md ("Python lang='cpp' opt-in C++ delegation");
        # an absent binary is the only automatic fallback, a C++ refusal propagates.
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import LineCliNotAvailable, populate_cpp_result
            try:
                populate_cpp_result(self)
                return self
            except LineCliNotAvailable as e:
                import warnings
                warnings.warn("SolverMAM: lang='cpp' requested but the C++ solver is "
                              "unavailable (%s); falling back to lang='python'." % e)

        # The RCAT methods moved to SolverAG. Name them rather than letting the
        # dispatch report an unknown method, so a caller carrying an old
        # options.method is told where they went. runAnalyzerChecks asks the
        # same helper BEFORE reporting an unlisted method, so whichever gate a
        # caller meets first, the answer is this one. Kept here for the
        # enableChecks=False path, which skips that gate entirely.
        moved = self.unsupportedMethodReason(getattr(self.options, 'method', 'default'))
        if moved:
            raise LineUnsupportedError(moved, error_id='LINE:unsupported:Method')

        # G-network signals belong to the RCAT analyzer alone: no MAM algorithm
        # reads sn.issignal, so every one of them would solve the model with the
        # signals turned into ordinary customers and report that as the answer.
        if getattr(self, 'enableChecks', True) and _has_signal_class(self.sn):
            raise LineUnsupportedError(
                'The %s method does not support G-network signals: no MAM algorithm reads '
                'sn.issignal, so this method would solve the model with every signal turned '
                'into an ordinary customer. Use SolverAG, whose RCAT methods are the only '
                'ones that model signals.' % self._select_method(), error_id='LINE:unsupported:Signal')

        # Method-aware feature-set gate (MATLAB @SolverMAM/runAnalyzer.m line 17):
        # reject models using features outside the MAM feature set (e.g.
        # LCFSPR scheduling) instead of silently mishandling them. Runs
        # before any dispatch, including the mapmap1 exact fast path.
        if getattr(self, 'enableChecks', True):
            model = getattr(self, 'network', None) or getattr(self, 'model', None)
            feat_used = None
            if model is not None:
                if hasattr(model, 'get_used_lang_features'):
                    feat_used = model.get_used_lang_features()
                elif hasattr(model, 'getUsedLangFeatures'):
                    feat_used = model.getUsedLangFeatures()
            if feat_used is not None:
                from ..base import SolverFeatureSet
                feat_supported = SolverFeatureSet()
                feat_supported.set_true(list(self.getMethodFeatureSet(getattr(self.options, 'method', 'default'))))
                ok, reason = SolverFeatureSet.supports_with_reason(feat_supported, feat_used)
                if not ok:
                    raise LineUnsupportedError('This model contains features not supported by the solver. '
                                               + (reason or ''), error_id=feature_refusal_id(reason))

        # A stochastic Petri net goes to the iSPN analyzer (spn_ispn): 'default'
        # routes every Place model there, as solver_mam_analyzer.m does, and
        # 'ispn' needs one. The queueing gates below read no Place field.
        ispn_reason = _ispn_refusal(self.sn, str(getattr(self.options, 'method', 'default')).lower())
        if ispn_reason:
            raise LineUnsupportedError(ispn_reason, error_id='LINE:unsupported:Structure')
        if _has_place(self.sn):
            from ...api.solvers.mam.ispn import solver_mam_ispn
            start_time = time.time()
            QN, UN, RN, TN, CN, XN, totiter, _info = solver_mam_ispn(self.sn, self.options)
            self.result = MAMResult(QN=QN, UN=UN, RN=RN, TN=TN, CN=CN, XN=XN, totiter=totiter,
                                    method='ispn', runtime=time.time() - start_time)
            self.result.AN = sn_get_arvr_from_tput(self.sn, TN)
            self.runtime = time.time() - start_time
            self._print_mam_banner('ispn')
            return self

        # A binding buffer a CLOSED class can fill: every MAM analyzer models a
        # finite buffer as a LOSS buffer, which is the open-class system, and
        # the closed routes read no capacity at all. mam_buffer_refusal is the
        # same predicate supportsModelMethod reports, so the gate and the run
        # give one sentence.
        if getattr(self, 'enableChecks', True):
            buffer_reason = mam_buffer_refusal(self.sn)
            if buffer_reason:
                raise LineUnsupportedError(buffer_reason, error_id='LINE:unsupported:FiniteCapacity')
            retrial_reason = mam_retrial_outside_shape_refusal(
                self.sn, str(getattr(self.options, 'method', 'default')).lower())
            if retrial_reason:
                raise LineUnsupportedError(retrial_reason, error_id='LINE:unsupported:Retrial')
            bulk_reason = mam_bulk_service_refusal(self.sn)
            if bulk_reason:
                raise LineUnsupportedError(bulk_reason, error_id='LINE:unsupported:BMAP')
            batch_reason = mam_batch_source_refusal(
                self.sn, str(getattr(self.options, 'method', 'default')).lower())
            if batch_reason:
                raise LineUnsupportedError(batch_reason, error_id='LINE:unsupported:BMAP')
            ld_reason = mam_default_ld_refusal(self.sn, str(getattr(self.options, 'method', 'default')))
            if ld_reason:
                raise LineUnsupportedError(ld_reason, error_id='LINE:unsupported:LoadDependence')
            # 'default' on a reneging model outside the MAP/M/s+G shape (a non-Markovian patience
            # among them) raises the gate's sentence, as MATLAB runAnalyzerChecks, the JAR and C++
            # do, not solver_mam_retrial's "No valid impatience configuration" wording.
            ren_reason = mam_default_reneging_refusal(self.sn, str(getattr(self.options, 'method', 'default')))
            if ren_reason:
                raise LineUnsupportedError(ren_reason, error_id='LINE:unsupported:Structure')

        # Finite Capacity Region: MAM does not enforce the aggregate per-region
        # job limit and would silently return the unconstrained answer.
        if getattr(self.sn, 'nregions', 0) > 0:
            raise LineUnsupportedError('This model uses a Finite Capacity Region (addRegion), which is '
                               'not supported by SolverMAM (the region\'s aggregate job limit is '
                               'not enforced). Use SolverCTMC, SolverJMT, SolverSSA or SolverLDES, '
                               'or setCapacity for a single-station limit.', error_id='LINE:unsupported:Region')

        method = self._select_method()


        start_time = time.time()

        # Discrete-time (slotted) models are recognized from the distributions
        # and routed to the Q-MAM discrete-time algorithms. The test must run
        # BEFORE sn_nonmarkov_toph below, which would fit a continuous PH to a
        # Geometric and erase the lattice; see _kb/06-solver-catalog.md for the
        # LAS-DA convention.
        from ...api.sn.predicates import sn_is_discrete_time
        is_dt, slot_length, _dt_info = sn_is_discrete_time(self.sn, self.options)
        if is_dt:
            from ...api.solvers.mam.dt import solver_mam_dt
            dt_ret = solver_mam_dt(self.sn, self.options, slot_length)
            self.result = MAMResult(QN=dt_ret.QN, UN=dt_ret.UN, RN=dt_ret.RN, TN=dt_ret.TN,
                                    CN=dt_ret.CN, XN=dt_ret.XN, totiter=dt_ret.totiter,
                                    method=dt_ret.method, runtime=time.time() - start_time)
            if self.result.TN is not None:
                self.result.AN = sn_get_arvr_from_tput(self.sn, self.result.TN)
            self.runtime = time.time() - start_time
            # the slotted path used to return before the banner, unlike every other MAM path
            self._print_mam_banner(dt_ret.method or method)
            return self

        # Synchronous approximation of an M/G/c/K station with dual bounds; the shape is mam_sync_applicable's,
        # which the gate and solver_mam_sync ask. It reads the DECLARED law, so it runs before sn_nonmarkov_toph.
        if method in SYNC_METHODS:
            ok, why, _ = mam_sync_applicable(self.sn, self.options)
            if not ok:
                raise LineUnsupportedError(why, error_id='LINE:unsupported:Structure')
            self.result = solver_mam_sync(self.sn, self.options)
        else:
            # Exact fast-path: single-class single-server open MAP/MAP/1 with a
            # correlated (non-renewal) MAP arrival or service, which the
            # decomposition methods only approximate. Uses the raw MAP blocks.
            from .algorithms.mapmap1_exact import solver_mam_mapmap1_exact
            self.result = solver_mam_mapmap1_exact(self.sn)

        if self.result is None:
            # Convert non-Markovian distributions (Det, Gamma, Weibull, Lognormal,
            # Pareto, Uniform) to PH before analysis. Matches MATLAB
            # solver_mam_analyzer.m:43-47: preserveDet keeps Det for the
            # exact MAP/D/c (Crommelin) dispatch in solver_mam_basic.
            from ...api.sn import sn_nonmarkov_toph
            opts_dict = {}
            if hasattr(self.options, '__dict__'):
                opts_dict = {k: v for k, v in self.options.__dict__.items() if not k.startswith('_')}
            elif isinstance(self.options, dict):
                opts_dict = dict(self.options)
            config = dict(opts_dict.get('config', {}) or {})
            # 'bgchain' builds a phase-type MIXTURE of the open service laws and
            # has no deterministic-service branch at all, so a Det that survives
            # to it arrives with no (D0,D1) pair to mix and must be FITTED to PH
            # instead. Every other method wants it preserved, so the exact
            # MAP/D/c branch can claim it. setdefault is what makes an explicit
            # config['preserveDet'] win, exactly as the reference's
            # `if ~isfield(options.config,'preserveDet')` guard does.
            #
            # THE REQUESTED METHOD DECIDES, NOT THE RESOLVED ONE. The reference
            # settles preserveDet at line 47, before the dispatch at lines
            # 151-186 has chosen anything, so a 'default' that goes on to
            # resolve to bgchain still preserves the Det. _select_method()
            # RESOLVES 'default', so reading it here would diverge.
            # 'censor' solves SolverCTMC's chain, which has no deterministic
            # clock either, so its Det is fitted to PH as for bgchain
            # (solver_mam_analyzer.m: preserveDet = ~any(strcmpi(method,{'bgchain','censor'}))).
            requested = str(opts_dict.get('method', 'default') or 'default')
            config.setdefault('preserveDet', requested.lower() not in ('bgchain', 'censor'))
            opts_dict['config'] = config
            # The conversion RETAGS procid to APH/ME/MAP, so afterwards nothing
            # names the law the user declared. MMAP[K]/G[K]/1 works off that law's
            # transform (sn.lst) rather than off the surrogate, so its gate needs
            # the tags as they stood here; only DET survives the retagging.
            if getattr(self.sn, 'procid', None) is not None:
                self.sn.procid_declared = np.array(self.sn.procid, dtype=object).copy()
            self.sn = sn_nonmarkov_toph(self.sn, opts_dict)

            # SetupTask stations are NOT dispatched to a dedicated solver:
            # MATLAB routes them through solver_mam_basic like any other model,
            # where the FCFS branch handles sn.hassetup stations and the
            # post-loop population wash makes the setup/delay-off queue length
            # inert (RN = S). A separate front-end solver here shadowed that
            # path and pinned LN host layers at a spurious throughput.
            if method == 'ldqbd':
                self.result = self._solve_ldqbd()
            elif method == 'censor':
                # SolverCTMC's chain solved by successive censoring of connected
                # LDQBDs (Baer et al. 2022, ldqbd_censor); the chain and the
                # metric extraction are SolverCTMC's own
                from .algorithms.censor import solver_mam_censor
                c_start = time.time()
                QN, UN, RN, TN, CN, XN, totiter, _info = solver_mam_censor(self.sn, self.options)
                self.result = MAMResult(QN=QN, UN=UN, RN=RN, TN=TN, CN=CN, XN=XN, totiter=totiter,
                                        method='censor', runtime=time.time() - c_start)
            elif method == 'fj':
                # Special handling for Fork-Join
                self.result = self._solve_fork_join()
            elif method in ('retrial', 'reneging'):
                # Retrial or reneging solver dispatch
                self.result = self._solve_retrial_reneging(method)
            else:
                # Standard algorithm dispatch
                algo_class = self.ALGORITHMS.get(method)
                if algo_class is None:
                    raise ValueError(f"Unknown method: {method}")

                # Method-aware feature gate: each decomposition algorithm
                # declares a structural applicability predicate. Gate here (the
                # standard dispatch branch) so an unsupported model is rejected
                # with a precise reason instead of silently mishandled; the
                # special/auto methods (fj, ldqbd, retrial, reneging, mna) are
                # dispatched above and keep their own handling.
                if getattr(self, 'enableChecks', True):
                    ok, reason = algo_class.supports_network(self.sn)
                    if not ok:
                        raise LineUnsupportedError(
                            "This model contains features not supported by the "
                            "MAM solver's '%s' method. %s" % (method, reason or ''),
                            error_id=feature_refusal_id(reason))

                algo = algo_class()
                self.result = algo.solve(self.sn, self.options)

                # The closed MNA outer bisection rescales each chain onto its
                # population as a last step, so a diverged run still returns
                # queue lengths that sum to N. Little's law on the unrescaled
                # R and T is what still reads the raw iterate; when it fails,
                # fall back to dec.source rather than report the collapse.
                if (str(self.options.method).lower() == 'default'
                        and method == 'mna_closed'
                        and not self._mna_conserves(self.result)):
                    dec = self.ALGORITHMS.get('dec.source')
                    self.result = dec().solve(self.sn, self.options)
                    method = 'dec.source'

        # Set Source station TN to arrival rates (matching MATLAB solver_mam_analyzer.m lines 135-140).
        # Not for 'censor', which answers on SolverCTMC's truncated chain: its
        # Source admits lambda*(1-p_K), and the nominal rate would differ from
        # SolverCTMC by exactly the blocked mass.
        if (method != 'censor' and self.result is not None and hasattr(self.result, 'TN')
                and self.result.TN is not None):
            from ...lang.base import SchedStrategy as SchedStrategyBase
            for i in range(self.sn.nstations):
                sched_i = self.sn.sched.get(i, None) if isinstance(self.sn.sched, dict) else (self.sn.sched[i] if i < len(self.sn.sched) else None)
                if sched_i is not None:
                    sched_name = sched_i.name if hasattr(sched_i, 'name') else str(sched_i)
                    sched_val = sched_i.value if hasattr(sched_i, 'value') else int(sched_i)
                    if sched_name == 'EXT' or sched_val == 16:
                        if i < self.result.TN.shape[0] and hasattr(self.sn, 'rates') and self.sn.rates is not None:
                            rates = np.asarray(self.sn.rates)
                            if i < rates.shape[0]:
                                # sn.rates is NaN at a Source for every class
                                # with no arrival process, so copying the whole
                                # row publishes NaN as that class's throughput.
                                # Its throughput through a Source it never
                                # visits is 0, which is the value MATLAB ends
                                # with after solver_mam_analyzer.m's
                                # TN(isnan(TN))=0 sweep. A NaN left here does
                                # not stay local: AN is a FLOW derived from TN,
                                # so one NaN row poisons every station's
                                # arrival rate in both classes.
                                row = rates[i, :]
                                finite = np.isfinite(row)
                                self.result.TN[i, finite] = row[finite]
                                self.result.TN[i, ~finite] = 0.0

        # Compute proper residence times from response times (WN = RN * visits / ref_visits)
        if self.result is not None and hasattr(self.result, 'RN') and self.result.RN is not None:
            self.result.WN = sn_get_residt_from_respt(self.sn, self.result.RN, None)

        # Compute proper arrival rates from throughputs using routing
        if self.result is not None and hasattr(self.result, 'TN') and self.result.TN is not None:
            self.result.AN = sn_get_arvr_from_tput(self.sn, self.result.TN)

        self.runtime = time.time() - start_time

        self._print_mam_banner(method)
        return self

    def _print_mam_banner(self, method):
        """Completion message (matches MATLAB verbose guard)."""
        if not self.options.verbose:
            return
        from line_solver.solvers.base import print_solver_banner
        py_version = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
        iter_count = getattr(self.result, 'totiter', 1) or 1
        lbl = method_label(self.options.method, method)
        text = (f"MAM analysis [method: {lbl}; type: {method_type('MAM', lbl)}; lang: python; env: {py_version}] "
                f"completed in {self.runtime:.6f}s.")
        if iter_count > 1:
            text += f" Iterations: {iter_count}."
        print_solver_banner(text)

    def _select_method(self) -> str:
        """Select method based on network type if method='default'.

        Matches MATLAB solver_mam_analyzer.m routing logic:
        1. Fork-Join topology -> 'fj'
        2. BMAP/PH/N/N retrial topology -> 'retrial'
        3. MAP/M/s+G reneging topology -> 'reneging'
        4. Single-class closed Delay+Queue -> 'ldqbd'
        5. Default -> 'dec.source'

        Returns:
            Selected method name
        """
        method = self.options.method

        # Fork-Join: MATLAB solver_mam_analyzer routes both 'default' and an
        # explicit 'dec.source' on a Fork-Join topology to the FJ solver, rather
        # than rejecting. Align to that ground truth here.
        if method in ('default', 'dec.source') and is_fork_join_network(self.sn):
            # FJ_codes covers only the homogeneous Source->Fork->K identical queues->Join->Sink topology;
            # any other OPEN fork-join goes to the MMAP decomposition with mmap_max synchronization
            # (MATLAB solver_mam_analyzer.m: fj_is_homogeneous, else dec.source.mmap), which used to
            # be refused here with "Not a valid Fork-Join network".
            if FJSolver(verbose=False).can_solve(self.sn)[0]:
                return 'fj'
            if np.all(np.isinf(np.asarray(self.sn.njobs, dtype=float))):  # sn_is_open_model
                return 'dec.source.mmap'
            # A fork that is not an open fork-join used to fall through to dec.source, whose decomposition has no
            # Join synchronization (solver_mam_analyzer.m refuses it the same way).
            raise LineUnsupportedError(
                "SolverMAM: the model carries a Fork but is not an open fork-join network, and the dec.source "
                "decomposition never charges the synchronization delay at the Join, so the response times would be "
                "those of the branches alone. Call method 'dec.source.mmap', which does charge the join, or use "
                "SolverMVA, SolverNC, SolverJMT or SolverLDES", error_id='LINE:unsupported:Fork')

        if method == 'default':
            # Auto-selection logic (Fork-Join already handled above)
            # Check for retrial/reneging topologies before defaulting
            from ...api.qsys.retrial import qsys_is_retrial, declares_reneging
            is_retrial, _ = qsys_is_retrial(self.sn)
            if is_retrial:
                return 'retrial'

            if declares_reneging(self.sn):
                return 'reneging'

            # Single-class closed Delay+Queue: the LD-QBD is exact (the
            # level-dependent arrival rate (N-n)*lambda captures the population
            # constraint that dec.source only approximates).
            if ldqbd_is_closed_delay_queue(self.sn):
                return 'ldqbd'

            # A closed model is the degenerate case of the background chain: with
            # no open work to take a share of the servers the chain is the EXACT
            # closed CTMC at chain granularity, so it dominates the mna fixed
            # point wherever its state space fits. _bgchain_affordable sizes that
            # state space and _bgchain_closed_exact checks the chain is built
            # from a service law it represents exactly.
            if check_closed_network(self.sn) and not _has_setup_station(self.sn) \
                    and BgchainAlgorithm.supports_network(self.sn)[0] \
                    and self._bgchain_affordable() and self._bgchain_closed_exact():
                return 'bgchain'

            # A closed model has no arrival stream for dec.source to build its
            # Poisson surrogate from: it replaces each closed chain by a source
            # at the current throughput iterate and never enforces the
            # population, so the answer neither conserves N nor separates the
            # classes. MNA closes the same traffic equations by bisecting the
            # per-class throughput against N.
            if check_closed_network(self.sn) and not _has_setup_station(self.sn) \
                    and self._mna_applies():
                return 'mna_closed'

            # Mixed: the closed classes are solved exactly as a background chain
            # and the open ones as QBDs driven by it, which is 4-5 significant
            # digits against CTMC where dec.source is 10-24% out.
            njobs = np.asarray(self.sn.njobs, dtype=float).ravel()
            is_mixed = bool(np.any(np.isinf(njobs)) and np.any(np.isfinite(njobs)))
            if is_mixed and not _has_setup_station(self.sn) \
                    and BgchainAlgorithm.supports_network(self.sn)[0] \
                    and self._bgchain_affordable():
                return 'bgchain'

            # Default to dec.source
            return 'dec.source'
        elif method == 'mna':
            # Auto-select between mna_open and mna_closed
            is_closed = check_closed_network(self.sn)
            return 'mna_closed' if is_closed else 'mna_open'
        else:
            return method

    def _bgchain_affordable(self) -> bool:
        """Whether the background chain this model needs is small enough to build.

        Mirrors the size clause of MATLAB bgchainApplies. The background chain
        enumerates the closed population vector over the stations the closed
        classes visit, so a large closed population makes bgchain_ctmc refuse
        the model outright. That refusal is right when the user asked for
        bgchain by name and wrong as a default, which must land on a method that
        answers: size the chain first and leave those models to dec.source. The
        limit is the one bgchain_ctmc enforces.
        """
        from .algorithms.bgchain import bgchain_states

        config = getattr(self.options, 'config', None) or {}
        if not isinstance(config, dict):
            config = dict(getattr(config, '__dict__', {}))
        bgstates_max = int(config.get('bgstates_max', 20000))
        return bgchain_states(self.sn, config) <= bgstates_max

    def _bgchain_closed_exact(self) -> bool:
        """Whether the background chain represents this closed model's service
        laws exactly.

        Mirrors MATLAB bgchainClosedExact in solver_mam_analyzer.m. A station that
        is not PS or INF must satisfy BOTH conditions below, because the
        background chain makes two separate first-moment substitutions there.

        1. bgchain_ctmc builds a station from the MEAN service time alone,
           which is exact at a PS or INF station (insensitive to the service law
           beyond its first moment) and under any discipline when the law IS
           exponential. At a FCFS station, and at an HOL or FCFSPRPRIO one, which
           bgchain admits only with a single priority level, the chain carries
           the phases of the jobs in service instead (_bgchain_ctmc_phased),
           which is EXACT when the model has ONE closed class (ruled
           2026-12-05). A non-exponential law is therefore accepted at such a
           station when the model has a single closed class and the law is a
           renewal phase-type: a Markovian (D0, D1) pair of rank-one D1, since
           the phased chain restarts every service from the entry vector and
           reads only D0. A correlated MAP, an ME or RAP representation, a Det
           kept unfitted, and every other discipline (LCFS, SIRO, ..., served at
           the mean) are still refused here.
        2. The capacity a station's closed jobs hold is split over the background
           classes in proportion to their COUNTS, which is service in random
           order. That is exact under PS, and exact under FCFS only when the
           classes are served at the SAME rate -- an FCFS station with
           class-dependent rates reads 25.2% off SolverCTMC on a two-chain closed
           cycle, against 3.5e-16 when the two rates are made equal.

        mna_closed carries the phase-type representation instead, so neither
        surrogate may be chosen as the DEFAULT. Asking for bgchain by name still
        gets it, with both approximations documented in BgchainAlgorithm.

        Compare the ProcessType BY NAME: the enum's numeric values differ across
        codebases (MATLAB EXP=0, Python EXP=1).
        """
        from ...constants import GlobalConstants, ProcessType
        from .algorithms.bgchain import _sched_name

        from .algorithms.bgchain import _PHASED_SCHED
        from .algorithms.mapmap1_exact import _is_markovian_map
        from ...api.qsys.retrial import _proc_to_d0d1
        from ...api.solvers.mam.handler import _is_renewal_map

        sn = self.sn
        procid = getattr(sn, 'procid', None)
        if procid is None:
            return False
        rates = np.asarray(getattr(sn, 'rates', None), dtype=float)
        # Clause 1 is relaxed only for a model with a single closed class, the
        # case in which the phased chain is exact.
        njobs = np.asarray(sn.njobs, dtype=float).ravel()
        single_closed = int(np.sum(np.isfinite(njobs))) == 1

        def renewal_ph(entry):
            d0d1 = _proc_to_d0d1(entry)
            if d0d1 is None or d0d1[0].size == 0 or d0d1[1].size == 0:
                return False
            D0 = np.asarray(d0d1[0], dtype=float)
            D1 = np.asarray(d0d1[1], dtype=float)
            if D0.shape != D1.shape or D0.shape[0] != D0.shape[1] \
                    or not np.all(np.isfinite(D0)) or not np.all(np.isfinite(D1)):
                return False
            return _is_markovian_map(D0, D1) and _is_renewal_map(D0, D1)

        for ist in range(int(sn.nstations)):
            sname = _sched_name(sn, ist)
            if sname in ('INF', 'PS', 'EXT'):
                continue
            phased_sched = sname in _PHASED_SCHED
            rate_here = None
            for r in range(int(sn.nclasses)):
                if rates.size and (not np.isfinite(rates[ist, r]) or rates[ist, r] <= 0):
                    continue
                try:
                    p = procid[ist][r] if not hasattr(procid, 'shape') else procid[ist, r]
                except (IndexError, TypeError, KeyError):
                    return False
                if p is None:
                    return False
                pname = p.name if hasattr(p, 'name') else str(p)
                if pname != ProcessType.EXP.name:
                    if not (single_closed and phased_sched and pname != ProcessType.DET.name
                            and renewal_ph(sn.proc[ist][r])):
                        return False
                if rate_here is None:
                    rate_here = float(rates[ist, r])
                elif abs(float(rates[ist, r]) - rate_here) > GlobalConstants.CoarseTol * rate_here:
                    return False
        return True

    def _mna_applies(self) -> bool:
        """Whether the closed MNA analyzer covers this model, AND is the better
        default for it.

        Mirrors MATLAB mnaApplies in solver_mam_analyzer.m, which is the
        correctness predicate plus two PREFERENCES. The correctness half is
        mam_mna_applicable (round-robin in open models only, no fork-join, one
        class per chain, no self-looping class, INF/PS/FCFS/EXT stations only);
        it used to be duplicated here, and this copy tested routing BY NAME
        against `sn.routing`, which holds plain ints, so the round-robin clause
        never fired.

        The preferences below refuse a model mna could still answer, and so
        belong to the DEFAULT choice alone: a caller naming 'mna' by hand gets
        it, exactly as in MATLAB.
        """
        ok, _ = mam_mna_applicable(self.sn)
        if not ok:
            return False

        sched = self.sn.sched if self.sn.sched else {}
        nservers = np.asarray(self.sn.nservers, dtype=float).ravel()
        for ist in range(int(self.sn.nstations)):
            s = sched.get(ist) if isinstance(sched, dict) else sched[ist]
            sname = getattr(s, 'name', None)
            # The PS branch of solver_mna_closed forms U = S*T and the geometric
            # bound from it WITHOUT dividing by the number of servers, so a
            # multiserver PS station is misrepresented; dec.source is exact on
            # the non-queueing regime (c >> N) that shape usually stands for.
            if sname == 'PS' and nservers[ist] > 1:
                return False
            # A multiclass FCFS station makes the flow sweep superpose one MMAP
            # per class and then solve MMAPPH1FCFS at level sum(N)+1: measured
            # against an exact CTMC that costs 12-61s where dec.source costs
            # 0.03s and is not more accurate (mean relative error 0.11-0.38
            # against 0.04-0.19). The single-class case is both cheap and
            # better, so keep only that one.
            if sname == 'FCFS' and int(self.sn.nclasses) > 1:
                return False

        return True

    def _mna_conserves(self, result) -> bool:
        """Whether the closed MNA outer bisection closed on N.

        Mirrors MATLAB mnaConserves in solver_mam_analyzer.m: the closed MNA
        algorithm rescales each chain onto its population as a last step, so a
        diverged bisection still returns queue lengths that sum to N and the
        failure is invisible in QN. R and T are NOT rescaled, so Little's law
        over the whole network, sum_i T(i,k)*R(i,k) = N_k, still reads the raw
        iterate: a converged run lands within 5e-4 of N and a diverged one is
        orders of magnitude out, or negative.
        """
        if result is None or result.QN is None or result.RN is None or result.TN is None:
            return False
        QN = np.asarray(result.QN, dtype=float)
        RN = np.asarray(result.RN, dtype=float)
        TN = np.asarray(result.TN, dtype=float)
        if not (np.all(np.isfinite(QN)) and np.all(np.isfinite(RN)) and np.all(np.isfinite(TN))):
            return False
        npred = np.sum(TN * RN, axis=0)
        njobs = np.asarray(self.sn.njobs, dtype=float).ravel()
        for k in range(int(self.sn.nclasses)):
            if not np.isfinite(njobs[k]) or njobs[k] <= 0:
                continue
            if abs(npred[k] - njobs[k]) > 0.01 * njobs[k]:
                return False
        return True

    def _solve_ldqbd(self) -> MAMResult:
        """Solve using LDQBD method.

        Returns:
            MAMResult
        """
        return LDQBDAlgorithm().solve(self.sn, self.options)

    def _solve_fork_join(self) -> MAMResult:
        """Solve Fork-Join network using FJ_codes.

        Returns:
            MAMResult with percentile response times attached
        """
        # Use FJ solver for topology validation and percentile computation
        fj_solver = FJSolver(verbose=self.options.verbose)

        # Validate Fork-Join topology
        can_solve, reason = fj_solver.can_solve(self.sn)
        if not can_solve:
            raise ValueError(f"Not a valid Fork-Join network: {reason}")

        # Stability (solver_mam_fj.m): every branch sees the whole arrival stream of the class, so
        # lambda >= mu is an unstable branch queue, whose M/M/1 closed forms would report a negative
        # QN and RN. Refused before any analysis, as in MATLAB, the JAR and C++.
        from .fj.extractor import fj_extract_params
        from line_solver.api.io.errors import LineNumericalError
        fj_params = fj_extract_params(self.sn)
        if fj_params is not None:
            for r in range(fj_params.nclasses):
                lam_r = float(fj_params.lambda_arr[r])
                mu_r = float(fj_params.service_rates[0, r])
                if lam_r >= mu_r:
                    raise LineNumericalError(
                        f"solver_mam_fj: class {r + 1} offers each fork-join branch a load of at least one: "
                        f"arrival rate {lam_r:.4f} >= service rate {mu_r:.4f} (rho = lambda/mu must be < 1).",
                        error_id='LINE:numerical:Instability')

        # First, solve using dec.source to get basic metrics
        dec_algo = DecSourceAlgorithm()
        result = dec_algo.solve(self.sn, self.options)

        # Compute percentiles for Fork-Join
        percentiles = [50, 75, 90, 95, 99]
        mean_rt = np.sum(result.RN[:, 0]) if result.RN.size > 0 else 1.0

        fj_result = fj_solver.compute_percentiles(self.sn, percentiles, mean_rt)

        if fj_result is not None:
            # Attach percentile results to main result
            result.percentile_results = {
                'percentiles': fj_result.percentiles,
                'response_times': fj_result.response_times,
                'mean_response_time': fj_result.mean_response_time,
                'K': fj_result.K,
                'mean_rt_input': mean_rt,
            }
            # The Join row carries the synchronization delay, the fork-to-join mean response time minus that of one
            # branch, with QLen by Little's law (solver_mam_fj.m); it used to be left at 0.
            from ...api.sn.network_struct import NodeType as _NT
            nt = [int(getattr(x, 'value', x)) for x in np.asarray(self.sn.nodetype).ravel()]
            n2s = np.asarray(self.sn.nodeToStation).ravel()
            qst = [int(n2s[i]) for i, t in enumerate(nt) if t == int(_NT.QUEUE) and n2s[i] >= 0]
            jst = [int(n2s[i]) for i, t in enumerate(nt) if t == int(_NT.JOIN) and n2s[i] >= 0]
            # the fork-to-join MEAN from the percentile law, E = int_0^1 Q(p) dp on a dense grid with an
            # exponential tail fitted to the last two quantiles (solver_mam_fj.m integrates the same law);
            # mean_response_time above only echoes its input
            grid = np.concatenate([np.arange(0.25, 99.0, 0.5), [99.25, 99.5, 99.75, 99.9, 99.95, 99.99]])
            dense = fj_solver.compute_percentiles(self.sn, list(grid), mean_rt)
            mfj = None
            if dense is not None:
                qv = np.asarray(dense.response_times, dtype=float)
                pv = grid / 100.0
                mfj = float(np.trapezoid(np.concatenate([[0.0], qv]), np.concatenate([[0.0], pv])))
                if qv[-1] > qv[-2]:
                    tau = (qv[-1] - qv[-2]) / np.log((1.0 - pv[-2]) / (1.0 - pv[-1]))
                    mfj += (1.0 - pv[-1]) * (qv[-1] + tau)
                result.percentile_results['mean_response_time'] = mfj
            if qst and jst and mfj is not None and np.isfinite(mfj):
                lam = float(result.TN[qst[0], 0])
                sync = float(mfj) - float(np.mean([result.RN[i, 0] for i in qst]))
                for j in jst:
                    result.TN[j, 0] = lam
                    result.UN[j, 0] = 0.0
                    result.RN[j, 0] = sync
                    result.QN[j, 0] = lam * sync

        result.method = 'fj'
        return result

    def _solve_retrial_reneging(self, method: str) -> MAMResult:
        """Solve retrial or reneging queue using dedicated solvers.

        Dispatches to solver_mam_retrial which handles both:
        1. BMAP/PH/N/N bufferless retrial queues
        2. MAP/M/s+G queues with reneging (MAPMsG)

        Matches MATLAB solver_mam_analyzer.m lines 72-93.

        Args:
            method: 'retrial' or 'reneging'

        Returns:
            MAMResult with performance metrics
        """
        from ...api.qsys.retrial import solver_mam_retrial

        # The predicate supportsModelMethod asks, so the gate that decides
        # whether to OFFER 'retrial' and this run cannot drift apart.
        ok, why = mam_retrial_applicable(self.sn)
        if not ok:
            raise ValueError(why)

        # Build options dict from SolverMAMOptions
        opts = {
            'iter_max': self.options.max_iter,
            'tol': self.options.tol,
            'verbose': self.options.verbose,
            'config': dict(self.options.config or {}),  # mapmsg_quantization
        }

        QN, UN, RN, TN, CN, XN, totiter, _perf = solver_mam_retrial(self.sn, opts)

        # TN from retrial solver is (M, K), MAMResult expects (M, K) for TN
        # but standard MAM uses (1, K) for system throughputs
        # Keep the full station-level TN for consistency with other MAM methods

        return MAMResult(
            QN=QN,
            UN=UN,
            RN=RN,
            TN=TN,
            CN=CN,
            XN=XN,
            totiter=totiter,
            method=method,
            runtime=0.0,
        )

    # =====================================================================
    # RESULT ACCESS METHODS (following SolverMVA pattern)
    # =====================================================================

    @staticmethod
    def listLALMethods() -> List[str]:
        """Methods available for a LAL Composition.

        'default' selects among the seven lowerings that follow it. Returns a
        fresh list on each call, as MATLAB and the JAR
        (SolverMAM.listLALMethods) do.
        """
        return ['default', 'finiteqbd', 'reachableqbd', 'infiniteqbd',
                'jackson', 'dec.source', 'parallelqbd', 'marked.thinning']

    @staticmethod
    def listValidMethods() -> List[str]:
        """List all valid solution methods.

        Returns:
            List of method names
        """
        # Network methods follow SolverMAM.m, minus the RCAT names ('inap',
        # 'inaprc', 'inapinf', 'exact') which moved to SolverAG. 'mna_open',
        # 'mna_closed' and 'fj' are INTERNAL resolution targets of the topology
        # router, not names a caller selects -- the reference resolves 'mna' to
        # the open or closed arm itself and reaches the fork-join route from
        # 'default' -- so they are dispatched but no longer advertised, exactly
        # as the reference does not advertise its own 'qiu' and 'reneging'.
        # The registry also contains Python LAL-only methods. Their structural
        # gate refuses ordinary Network inputs; a Composition exposes the
        # applicable choice through supportsModelMethod and its capability report.
        from line_solver.solvers import method_registry
        return method_registry.methods('MAM')

    @staticmethod
    def supports(sn, method: str) -> Tuple[bool, Optional[str]]:
        """Check if method can solve this network.

        Args:
            sn: NetworkStruct
            method: Method name

        Returns:
            (can_solve, reason_if_not)
        """
        algo_class = SolverMAM.ALGORITHMS.get(method)
        if algo_class is None:
            # 'default', 'exact' and 'retrial' name analyzers the topology
            # router reaches rather than entries of ALGORITHMS: 'default' is the
            # router itself, 'exact' is the RCAT alias (grouped with
            # inap/inaprc/inapinf by solver_mam_analyzer.m) and 'retrial' is
            # the BMAP/PH/N/N analyzer. All three are advertised by
            # listValidMethods, so this must not call them unknown; their
            # structural applicability is decided by supportsModelMethod.
            if method in ('default', 'retrial', 'censor') or method in _RCAT_METHODS:
                return True, None
            if method in SYNC_METHODS:
                ok, why, _ = mam_sync_applicable(sn)
                return ok, (why or None)
            return False, f"Unknown method: {method}"

        return algo_class.supports_network(sn)

    def resolveMethod(self, options):
        """The identity, as MATLAB SolverMAM (which has no override): 'default'
        is gated as itself, and the topology router (_select_method) picks the
        algorithm inside the run, where MATLAB's dispatch does."""
        return getattr(options, 'method', 'default')

    def getMethodFeatureSet(self, method):
        """Per-method feature deltas on the base MAM envelope. Only 'mna'
        resolves a round-robin split (npfqn_traffic_split_rr in solver_mna_open);
        the closed branch has no counterpart and is rejected in
        supportsModelMethod. Mirrors the MATLAB/JAR
        SolverMAM.getMethodFeatureSet."""
        feats = set(SolverMAM.getFeatureSet())
        if method == 'mna':
            feats.add('RoutingStrategy_RROBIN')
            # the flow sweep updates INF, PS and FCFS stations only: a priority
            # station would keep a zero queue length (mam_mna_applicable says
            # so by name). Same withdrawal as MATLAB SolverMAM.getMethodFeatureSet.
            feats -= {'SchedStrategy_HOL', 'SchedStrategy_FCFSPRPRIO'}
        if method == 'dec.mmap':
            # dec.mmap is an OPEN-network departure-process fixed point: it
            # iterates on arrival streams a closed population does not have,
            # and its station ladder serves EXT, FCFS, HOL, FCFSPRPRIO and PS
            # only. Both restrictions are things the model HAS, so both belong
            # here rather than in supportsModelMethod; the handler raises the
            # matching message when the method is named by hand. Until this
            # delta existed the gate offered dec.mmap on every closed model and
            # the call died in MAMResult with four missing arguments, because
            # the handler had returned an empty result the caller unpacked.
            # Fork-join goes too: the sweep uses the plain traffic step, which
            # has no synchronization -- which is why the topology router sends a
            # fork-join model from 'default'/'dec.source' to the FJ solver and
            # never here. Left declared, the gate offered dec.mmap on an open
            # fork-join model and the departure process it then built had no
            # recurrent state.
            feats -= {'ClosedClass', 'SelfLoopingClass', 'SchedStrategy_INF',
                      'Fork', 'Join', 'Forker', 'Joiner'}
        # ldqbd_solver is the only MAM algorithm that reads sn.lldscaling: it
        # applies the level-dependent factor in each departure block. 'default'
        # declares it because the single-class closed Delay+Queue shape routes
        # there, and supportsModelMethod refuses a load-dependent model outside
        # that shape -- a featset cannot see topology, and the dec.source
        # decomposition would otherwise solve every level at the nominal rate.
        if method in ('default', 'ldqbd'):
            feats.add('LoadDependence')
        # 'censor' solves SolverCTMC's chain of the network, so it reads
        # sn.lldscaling as that chain does; the chain has no setup/delay-off
        # clock, and the method stays off fork-join. Whether the chain is a
        # system of connected LDQBDs is structural and decided by the analyzer,
        # which refuses by name. Mirrors MATLAB SolverMAM.getMethodFeatureSet.
        if method == 'censor':
            feats.add('LoadDependence')
            feats -= {'SetupDelayOff', 'Fork', 'Join', 'Forker', 'Joiner'}
        # Reneging reaches 'default' and 'retrial' through the MAP/M/s+G analyzer
        # only; supportsModelMethod refuses a patience outside that shape.
        if method in ('default', 'retrial'):
            feats.add('Reneging')
        # RETRIAL (recorded since 2026-09-05) is served by the BMAP/PH/N/N
        # retrial analyzer alone, which 'default' and 'dec.source' route to on
        # that shape and 'retrial' names. Every other algorithm reads no
        # sn.retrial* field and would answer with the refused jobs simply lost,
        # so the base grant is withdrawn there; supportsModelMethod refuses an
        # orbit OUTSIDE that shape for the two routing names.
        if method not in ('default', 'dec.source', 'retrial'):
            feats.discard('Retrial')
        # FINITECAPACITY (registry name since 2026-09-05): the open-network
        # analyzers carry a finite buffer as a loss buffer (M/M/c/K and
        # MMAP[K]/G/1/K in the basic analyzer, truncate-and-renormalize in the
        # decomposition and the open network analysis, the bufferless N/N
        # station of the retrial analyzer), so the base envelope declares it.
        # The two chains that read no sn.cap withdraw it: the LD-QBD levels run
        # to the population or the cutoff, and the background chain to the state
        # cap. A buffer a CLOSED class can fill is refused for every method by
        # mam_buffer_refusal (a closed job blocks, a loss formula does not).
        if method in ('ldqbd', 'bgchain'):
            feats.discard('FiniteCapacity')
        if method in SYNC_METHODS:
            # one M/G/c/K station; the shape is mam_sync_applicable's
            feats -= {'SetupDelayOff', 'SchedStrategy_HOL', 'SchedStrategy_FCFSPRPRIO', 'Reneging',
                      'Fork', 'Join', 'Forker', 'Joiner'}
        # LCFS-PR is solved by solver_mam_basic alone (Takine's matrix product
        # form), which 'default', 'dec.source' and 'dec.poisson' reach; every
        # other algorithm would serve the station FCFS or refuse it, so the base
        # grant is withdrawn there. Mirrors MATLAB SolverMAM.getMethodFeatureSet.
        if method not in ('default', 'dec.source', 'dec.poisson'):
            feats.discard('SchedStrategy_LCFSPR')
        if method in ('default', 'ispn'):
            # the iSPN analyzer (spn_ispn); the net's shape is _ispn_refusal's
            feats |= set(_SPN_FEATURES)
        return feats

    get_method_feature_set = getMethodFeatureSet

    def unsupportedMethodReason(self, method):
        """The forwarding address for the RCAT names, which are SolverAG's now.

        Asks nothing of the model, so ``runAnalyzerChecks`` can call it before
        the struct is built; ``supportsModelMethod`` and ``runAnalyzer`` return
        the same string, so a caller gets one answer whichever gate it meets
        first.
        """
        if method in _RCAT_METHODS:
            return ('The %s method moved to SolverAG: RCAT decomposes the model into '
                    'cooperating agents rather than decomposing traffic, and no MAM '
                    "algorithm shares its machinery. Use SolverAG(model, '%s')."
                    % (method, method))
        return ''

    unsupported_method_reason = unsupportedMethodReason

    def unsupported_refusal_id(self, method, reason):
        """The censor size screen (censor_applicable) refuses with
        LINE:unsupported:StateSpace, the id the analyzer raises for the same cap
        on the generated chain; any other refusal is the base rule. Mirrors
        MATLAB/JAR SolverMAM.unsupportedRefusalId."""
        if method == 'censor' and reason and 'censor_states_max' in reason:
            return 'LINE:unsupported:StateSpace'
        return super().unsupported_refusal_id(method, reason)

    def supportsModelMethod(self, method):
        """Method-aware gate for MAM. Each decomposition algorithm declares a
        structural applicability predicate (supports_network), so delegate to it.
        For the special/auto-dispatched methods (mna, ldqbd, fj, retrial,
        reneging) that have no flat per-algorithm predicate, fall back to the
        per-method feature set. Returns (bool, reason)."""
        if self._lal_composition:
            if self._lal_lowering_reason is not None:
                return False, self._lal_lowering_reason
            snapshot = self.model._model()
            if any(not isinstance(x, int) or isinstance(x, bool) or x <= 0
                   for x in (self.options.lal_max_phases, self.options.lal_max_states)):
                return False, 'lal_max_phases and lal_max_states must be positive integers.'
            from ...lal.core import model_features
            features = model_features(snapshot)
            if features or any(a.discrete for a in snapshot.agents.values()):
                return False, ('SolverMAM LAL methods recognize timed hand-declared agents only; the '
                               f'composition uses {", ".join(sorted(features)) or "discrete-time"} actions.')
            unbounded = [a for a in snapshot.agents.values() if a.unbounded_queue]
            if unbounded:
                if len(unbounded) > 1 or method == 'jackson':
                    if method not in ('default', 'jackson', 'dec.source', 'parallelqbd', 'marked.thinning'):
                        return False, 'Multiple unbounded queues require jackson, dec.source, parallelqbd or marked.thinning.'
                    if self.options.lal_level_agent is not None:
                        return False, 'This network lowering does not select a single level agent.'
                    if self.options.lal_traffic_method not in ('auto', 'exact', 'compress', 'interpos'):
                        return False, 'lal_traffic_method must be auto, exact, compress or interpos.'
                    from .lal_jackson import recognize
                    recognized, reason = recognize(snapshot)
                    jackson_reason = reason
                    if method not in ('dec.source', 'parallelqbd', 'marked.thinning') and recognized is not None:
                        if self.options.lal_traffic_method not in ('auto', 'exact'):
                            return False, 'Jackson lowering does not use marked-traffic fitting.'
                        return True, ''
                    if method == 'jackson':
                        return False, reason
                    from .lal_map_network import recognize as recognize_map
                    recognized, reason = recognize_map(snapshot)
                    map_reason = reason
                    if method == 'dec.source':
                        return recognized is not None, reason
                    from .lal_parallel_qbd import recognize as recognize_parallel
                    parallel_recognized, parallel_reason = recognize_parallel(snapshot)
                    if method != 'marked.thinning' and parallel_recognized is not None:
                        if self.options.lal_traffic_method in ('auto', 'exact'):
                            return True, ''
                        if method == 'parallelqbd':
                            return False, 'Parallel QBD currently requires exact source phases.'
                    if method == 'parallelqbd':
                        return False, parallel_reason
                    if method != 'marked.thinning' and recognized is not None:
                        return True, ''
                    recognized, reason = recognize_map(snapshot, allow_split=True)
                    if recognized is None and method == 'default':
                        # Each recognizer was tried in turn: report why each refused,
                        # not only the last one consulted.
                        if parallel_recognized is not None:
                            parallel_reason = 'Parallel QBD currently requires exact source phases.'
                        reason = ('No LAL network lowering applies. '
                                  f'jackson: {jackson_reason} dec.source: {map_reason} '
                                  f'parallelqbd: {parallel_reason} marked.thinning: {reason}')
                    return recognized is not None, reason
                if self.options.lal_level_agent is not None and self.options.lal_level_agent != unbounded[0].name:
                    return False, 'Infinite QBD requires the unbounded queue as its selected level.'
                if method not in ('default', 'infiniteqbd'):
                    return False, 'Unbounded LAL queues support the infiniteqbd MAM method.'
                if self.options.lal_traffic_method not in ('auto', 'exact', 'compress', 'interpos'):
                    return False, 'lal_traffic_method must be auto, exact, compress or interpos.'
                return True, ''
            if method not in ('default', 'finiteqbd', 'reachableqbd'):
                return False, 'Finite LAL compositions support the finiteqbd and reachableqbd MAM methods.'
            if method == 'reachableqbd' and self.options.lal_traffic_method not in ('auto', 'exact'):
                return False, 'reachableqbd does not use traffic reduction.'
            if self.options.lal_traffic_method not in ('auto', 'exact', 'compress', 'interpos'):
                return False, 'lal_traffic_method must be auto, exact, compress or interpos.'
            from .lal_qbd import structure
            phases = self.options.lal_max_phases if self.options.lal_traffic_method == 'exact' and method != 'reachableqbd' else 10**100
            states = self.options.lal_max_states if self.options.lal_traffic_method == 'exact' and method != 'reachableqbd' else 10**100
            level, reason = structure(snapshot, phases, states, self.options.lal_level_agent)
            return level is not None, reason
        if method in _LAL_METHODS:
            return False, 'This MAM method requires a LAL Composition.'
        # G-network signals belong to the RCAT analyzer alone. Refuse them by
        # name here so the message says which method to call: the per-method
        # feature set already clears the signal names for every other method,
        # no MAM algorithm reads sn.issignal.
        moved = self.unsupportedMethodReason(method)
        if moved:
            return False, moved
        ispn_reason = _ispn_refusal(self.sn, str(method).lower())
        if ispn_reason:
            return False, ispn_reason
        if _has_place(self.sn):
            return True, ''
        if _has_signal_class(self.sn):
            return False, ('The %s method does not support G-network signals: no MAM '
                           'algorithm reads sn.issignal, so this method would solve the '
                           'model with every signal turned into an ordinary customer. Use '
                           'SolverAG, whose RCAT methods are the only ones that model '
                           'signals.' % method)
        # A binding buffer a CLOSED class can fill: the base envelope declares
        # FiniteCapacity because the open-network analyzers carry a loss buffer,
        # and no feature name can say "open classes only" about it, so the
        # closed half is structural. Same predicate runAnalyzer raises.
        buffer_reason = mam_buffer_refusal(self.sn)
        if buffer_reason:
            return False, buffer_reason
        # A retrial orbit reaches 'default' and 'dec.source' only through the
        # BMAP/PH/N/N shape that routes them to the retrial analyzer; outside it
        # dec.source reads no sn.retrial* field and would answer with the refused
        # jobs lost. Refuse by name instead (MATLAB SolverMAM.supportsModelMethod).
        retrial_reason = mam_retrial_outside_shape_refusal(self.sn, method)
        if retrial_reason:
            return False, retrial_reason
        bulk_reason = mam_bulk_service_refusal(self.sn)
        if bulk_reason:
            return False, bulk_reason
        batch_reason = mam_batch_source_refusal(self.sn, method)
        if batch_reason:
            return False, batch_reason
        ld_reason = mam_default_ld_refusal(self.sn, method)
        if ld_reason:
            return False, ld_reason
        reneging_reason = mam_default_reneging_refusal(self.sn, method)
        if reneging_reason:
            return False, reneging_reason
        if method == 'retrial':
            # A "must be present" rule, which a feature set cannot state: it
            # says which constructs are ACCEPTED, so it can refuse a model for
            # having something and never for lacking it. solver_mam_retrial
            # needs an impatience configuration to analyze, and
            # mam_retrial_applicable is the same predicate
            # _solve_retrial_reneging asks before running it.
            ok, why = mam_retrial_applicable(self.sn)
            if not ok:
                return False, why
        if method == 'mna':
            # the full correctness predicate, ported from MATLAB; this used to
            # be the round-robin clause alone, and it raised rather than
            # answering. See mam_mna_applicable.
            ok, why = mam_mna_applicable(self.sn)
            if not ok:
                return False, why
        # ldqbd_solver is the only MAM algorithm that reads sn.lldscaling. A
        # decomposition method reaches its structural predicate below, which is
        # about topology and class mix and says nothing about the declared
        # features, so the load-dependent scaling would be dropped silently.
        if method not in ('default', 'ldqbd', 'censor') and _has_nontrivial_lld(self.sn):
            return False, ('This model uses load-dependent service rates, which the %s method '
                           'does not read: it would solve every level at the nominal rate. Use '
                           'method \'ldqbd\', which applies the level-dependent factor in each '
                           'departure block.' % method)
        if method in SYNC_METHODS:
            # One M/G/c/K station of a deterministic or phase-type law: mam_sync_applicable, which the
            # analyzer arm also asks.
            ok, why, _ = mam_sync_applicable(self.sn, self.options)
            if not ok:
                return False, why
        algo_class = SolverMAM.ALGORITHMS.get(method)
        if algo_class is not None:
            ok, reason = algo_class.supports_network(self.sn)
            if not ok:
                return False, (reason or '')
        # THE STRUCTURAL PREDICATE IS NOT THE WHOLE GATE, and returning on it
        # was the bug. supports_network answers about TOPOLOGY and class mix --
        # how many stations, open or closed, which scheduling shape the
        # decomposition needs -- and says nothing about the constructs the model
        # is built from, so a decomposition method sailed through it on a model
        # holding a Cache, a replacement strategy and a cache class switcher,
        # none of which SolverMAM declares. findSolver then offered five MAM
        # methods on a cache model and each died at run time with the very
        # feature message this gate should have carried. MATLAB ends the same
        # method with supportsModelMethod@NetworkSolver for exactly this reason;
        # falling through to the feature-set gate below is that ending.
        if method == 'censor':
            # dense level blocks: the worst-case chain must fit
            # options.config['censor_states_max'], the cap the analyzer applies
            # to the generated chain (MATLAB mam_censor_applicable)
            from .algorithms.censor import censor_applicable
            ok, why = censor_applicable(self.sn, self.options)
            if not ok:
                return False, why
        model = getattr(self, 'model', None)
        if model is None:
            return True, ''
        if hasattr(model, 'get_used_lang_features'):
            feat_used = model.get_used_lang_features()
        elif hasattr(model, 'getUsedLangFeatures'):
            feat_used = model.getUsedLangFeatures()
        else:
            return True, ''
        from ..base import SolverFeatureSet
        feat_supported = SolverFeatureSet()
        feat_supported.set_true(list(self.getMethodFeatureSet(method)))
        return SolverFeatureSet.supports_with_reason(feat_supported, feat_used)

    resolve_method = resolveMethod
    supports_model_method = supportsModelMethod

    @staticmethod
    def getFeatureSet() -> set:
        """Get set of features supported by SolverMAM.

        Returns the canonical feature names (mirrors MATLAB
        SolverMAM.getFeatureSet and the JAR SolverMAM).
        """
        return {
            'Sink', 'Source',
            'Fork', 'Join', 'Forker', 'Joiner',
            'Delay', 'DelayStation', 'Queue',
            'APH', 'Coxian', 'Cox2', 'Erlang', 'Exp', 'HyperExp', 'MMPP2', 'MAP', 'MMAP', 'MPH', 'DMAP', 'ME', 'RAP',
            # Geometric and DiscreteUniform are the lattice laws of the
            # discrete-time path, solved by the Q-MAM discrete-time queues
            'Geometric', 'DiscreteUniform',
            'Det', 'Gamma', 'Lognormal', 'Pareto', 'Uniform', 'Weibull', 'LogLogistic', 'MassAtOrigin',
            'StatelessClassSwitcher', 'InfiniteServer',
            'ClassSwitch',
            'SharedServer', 'Buffer', 'Dispatcher',
            'Server', 'JobSink', 'RandomSource', 'ServiceTunnel',
            'SchedStrategy_INF', 'SchedStrategy_PS', 'SchedStrategy_HOL',
            'SchedStrategy_FCFS', 'SchedStrategy_FCFSPRPRIO',
            # solver_mam_basic: Takine's MMAP[K]/G[K]/1 LCFS-PR
            'SchedStrategy_LCFSPR',
            'RoutingStrategy_PROB', 'RoutingStrategy_RAND',
            'ClosedClass', 'SelfLoopingClass',
            'OpenClass',
            'Retrial', 'BMAP', 'PH',
            # Open stations are solved exactly by qbd_setupdelayoff; closed
            # stations use the per-instance cold-start race of the
            # hassetup branch.
            'SetupDelayOff',
            # c-server stations (every analyzer reads sn.nservers; the slotted
            # path's single-server rule stays structural) and finite buffers as
            # LOSS buffers, see getMethodFeatureSet and mam_buffer_refusal for
            # the closed-class refusal.
            'MultiServer', 'FiniteCapacity',
        }

    @staticmethod
    def defaultOptions() -> SolverMAMOptions:
        """Get default solver options.

        Returns:
            SolverMAMOptions with default values
        """
        return SolverMAMOptions()

    # =====================================================================
    # CDF AND PERCENTILE METHODS
    # =====================================================================

    def getCdfRespT(self, R: Optional[np.ndarray] = None) -> List[Dict]:
        """Get response time CDF as the exact matrix-analytic passage-time law.

        The native twin of MATLAB @SolverMAM/getCdfRespT.m: it runs
        solver_mam_passage_time on the Source + single queue open model
        (FCFS/HOL through the MMAPPH1FCFS sojourn PH law, PS through the
        Masuyama-Takine MAP/M/1-PS distribution). This used to fit an
        exponential to the mean, which agreed with the reference on the mean
        by construction and nowhere else.

        Args:
            R: Optional response time handles, accepted for signature
               compatibility and not read (the passage-time analysis computes
               every class at the queue anyway).

        Returns:
            RD[i][r], an (n, 2) array of [F, t] (MATLAB's cell shape,
            ``cdf_cell``); every entry None, after a warning, on a topology the
            analysis does not cover.
        """
        _refuse_place(self.sn, 'getCdfRespT')
        from ..base import solver_cdf_cell
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import cdf_respt_via_jar
            return solver_cdf_cell(self, cdf_respt_via_jar(self))
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import mam_cdf_respt_via_cpp
            return solver_cdf_cell(self, mam_cdf_respt_via_cpp(self))
        if self.result is None:
            self._ensureAvgResults()

        from .passage_time import solver_mam_passage_time
        return solver_cdf_cell(self, solver_mam_passage_time(self.sn, self.options))

    def getPerctRespT(
        self,
        percentiles: Optional[List[float]] = None,
        jobclass: Optional[int] = None,
        method: Optional[str] = None
    ) -> Tuple[List[Dict], pd.DataFrame]:
        """Extract percentiles from response time distribution.

        Args:
            percentiles: List of percentiles (0-100). Default: [50, 75, 90, 95, 99]
            jobclass: Optional class filter (1-based)
            method: 'forktail' for the topology-driven fork-join tail approximation, which is not
                solver-specific (MATLAB hands it back to @NetworkSolver/getPerctRespT.m)

        Returns:
            Tuple of (percentile_list, percentile_table)
        """
        _refuse_place(self.sn, 'getPerctRespT')
        if method is not None and str(method).lower() == 'forktail':
            from ...api.fjnative import forktail_percentiles
            if percentiles is None:
                percentiles = [10, 25, 50, 75, 90, 95, 99]
            return forktail_percentiles(self, percentiles, jobclass)
        if percentiles is None:
            percentiles = [50, 75, 90, 95, 99]

        percentiles = np.asarray(percentiles)
        percentiles = np.clip(percentiles, 0.01, 99.99)
        percentiles_normalized = percentiles / 100.0

        if self.result is None:
            self._ensureAvgResults()

        # Check for Fork-Join percentile results
        if hasattr(self.result, 'percentile_results') and self.result.percentile_results:
            fj_percs = self.result.percentile_results
            req = [float(p) for p in np.ravel(percentiles)]
            if [float(p) for p in fj_percs['percentiles']] != req:
                # the solve computed the default list; answer the percentiles actually asked for
                again = FJSolver(verbose=False).compute_percentiles(self.sn, req, fj_percs.get('mean_rt_input'))
                if again is not None:
                    fj_percs = {'percentiles': again.percentiles, 'response_times': again.response_times}
            PercRT = [{
                'station': 'ForkJoin',
                'class': 1,
                'percentiles': fj_percs['percentiles'],
                'values': fj_percs['response_times'],
            }]
            rows = []
            for p, v in zip(fj_percs['percentiles'], fj_percs['response_times']):
                rows.append({'Percentile': p, 'RespT': v})
            return PercRT, pd.DataFrame(rows)

        # A fork-join that is not the homogeneous FJ_codes topology was solved by dec.source.mmap, which
        # yields means only, and the passage-time CDF has no fork-join arm: name the reason instead of
        # returning exponential-of-the-mean percentiles (MATLAB getPerctRespT.m)
        if is_fork_join_network(self.sn):
            _, why = FJSolver(verbose=False).can_solve(self.sn)
            raise LineUnsupportedError(
                "SolverMAM computes fork-join response-time percentiles only on the "
                "Source->Fork->K identical queues->Join->Sink topology (Qiu-Perez-Harrison FJ_codes): "
                "%s. Use get_perct_resp_t(p, None, 'forktail') for the topology-driven approximation."
                % why, error_id='LINE:unsupported:Fork')

        R = self.result.RN
        nstations, nclasses = R.shape

        PercRT = []
        rows = []
        perc_col_names = [f"P{np.format_float_positional(float(p), trim='-')}" for p in percentiles]

        # Extract station/class names if available
        station_names = getattr(self.sn, 'nodenames', None) or [f'Station{i}' for i in range(nstations)]
        class_names = getattr(self.sn, 'classnames', None) or [f'Class{r}' for r in range(nclasses)]

        # The real passage-time laws, where the analysis covers the model; the
        # exponential of the mean stays only as the fallback for cells with no law
        from ..base import cdf_cells
        cdf_by_cell = {(ci + 1, cr + 1): {'t': t, 'p': F}
                       for ci, cr, F, t in cdf_cells(self.getCdfRespT())}

        for i in range(nstations):
            for r in range(nclasses):
                if jobclass is not None and (r + 1) != jobclass:
                    continue

                mean_resp_t = R[i, r]
                if mean_resp_t <= 0:
                    continue

                law = cdf_by_cell.get((i + 1, r + 1))
                if law is not None and len(law['t']) > 0:
                    # Invert the tabulated CDF by interpolation
                    perc_values = np.interp(percentiles_normalized,
                                            np.asarray(law['p']).ravel(),
                                            np.asarray(law['t']).ravel())
                else:
                    # Exponential approximation for percentiles
                    lambda_rate = 1.0 / mean_resp_t
                    perc_values = -np.log(1 - percentiles_normalized) / lambda_rate

                PercRT.append({
                    'station': i + 1,
                    'class': r + 1,
                    'percentiles': percentiles.tolist(),
                    'values': perc_values.tolist(),
                })

                row_data = {
                    'Station': station_names[i] if i < len(station_names) else f'Station{i}',
                    'Class': class_names[r] if r < len(class_names) else f'Class{r}',
                }
                for perc_col, perc_val in zip(perc_col_names, perc_values):
                    row_data[perc_col] = perc_val
                rows.append(row_data)

        PercTable = pd.DataFrame(rows) if rows else pd.DataFrame()
        return PercRT, PercTable

    # =====================================================================
    # PROBABILITY METHODS
    # =====================================================================

    def getProb(self, node: int, state=None):
        """State probability of a (level, phase) pair, or the full matrix.

        Port of MATLAB @SolverMAM/getProb.m. QBD analysis is a single-queue
        method, so a network with more than one queue station is refused by
        name rather than approximated.

        Args:
            node: node object, or its 0-based node index
            state: [level, phase] pair, or None for the whole matrix

        Returns:
            scalar probability, or the (levels x phases) matrix when state is None
        """
        _refuse_place(self.sn, 'getProb')
        import numpy as np
        from ...api.mam.map_analysis import map_prob
        from ...lang.base import NodeType

        # Accept a node object, as every other solver's getProb does: resolve it to the 0-based node index used below.
        if not isinstance(node, (int, np.integer)):
            node = node.get_index0()
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import mam_prob_via_cpp
            P = mam_prob_via_cpp(self, int(node) + 1)['joint']
            if state is None:
                return P
            level, phase = (int(state[0]), int(state[1])) if len(state) >= 2 \
                else (int(state[0]), 1)
            if level < 0 or phase < 1 or level + 1 > P.shape[0] or phase > P.shape[1]:
                return 0.0
            return float(P[level, phase - 1])

        sn = self.sn
        if node >= sn.nnodes:
            raise ValueError("getProb: node number exceeds the number of nodes in the model.")
        ist = int(sn.nodeToStation[node])
        if ist < 0:
            raise ValueError("getProb: specified node is not a station.")

        queue_stations = sum(1 for i in range(sn.nstations)
                             if sn.nodetype[int(sn.stationToNode[i])] == NodeType.QUEUE)
        if queue_stations > 1:
            raise LineUnsupportedValueError(
                "getProb is not supported for networks with multiple queues in SolverMAM. "
                "The MAM solver uses QBD (quasi-birth-death) analysis, which is fundamentally "
                "a single-queue method. Use SolverCTMC or SolverSSA for state probabilities in "
                "networks with multiple queues.", error_id='LINE:unsupported:Analysis')
        if queue_stations == 0:
            raise ValueError("getProb: model does not contain any queue stations.")

        if self.result is None:
            self.runAnalyzer()

        Pstate = self._mam_joint_level_phase(ist)
        if state is None:
            return Pstate
        level, phase = int(state[0]), int(state[1])
        if level + 1 > Pstate.shape[0] or phase > Pstate.shape[1] or level < 0 or phase < 1:
            return 0.0
        return float(Pstate[level, phase - 1])

    prob = getProb

    def _mam_joint_level_phase(self, ist: int):
        """(levels x phases) joint, as MATLAB @SolverMAM/getProb.m builds it.

        Level marginal from MMAPPH1FCFS ncDistr over an aggregate MMAP built
        from the class throughputs; phase factor from the TIME-STATIONARY phase
        distribution map_prob, weighted by class throughput.

        map_prob, NOT map_pie: map_pie is the embedded equilibrium at departure
        instants, the phase a service STARTS in, which for an Erlang-2 is [1 0]
        and gave P(phase 2) = 0 at every level for a server spending half its
        busy time in phase 2. Phases are still taken independent of level, where
        an exact QBD has pi_n = pi_1 R^(n-1); that approximation is deliberate
        and matches the reference.
        """
        import numpy as np
        from ...api.mam.map_analysis import map_prob
        from ...lib.thirdparty.butools.queues import MMAPPH1FCFS

        sn = self.sn
        from ...lang.base import NodeType
        # The QBD describes the one queue of the model, so any other station (e.g. a Delay) is refused by name
        node = int(np.ravel(sn.stationToNode)[ist])
        if sn.nodetype[node] != NodeType.QUEUE:
            raise LineUnsupportedValueError(
                "getProb in SolverMAM analyzes the queue station of the model; station %s is not a queue. "
                "Use SolverCTMC or SolverSSA for its probabilities." % sn.nodenames[node],
                error_id='LINE:unsupported:Topology')
        K = sn.nclasses
        N = np.asarray(sn.njobs, dtype=float).flatten()
        # THE OPEN LEVEL COUNT IS THE REFERENCE'S 100, not an arbitrary 20: an
        # open queue's length is unbounded and the table has to stop somewhere,
        # and @SolverMAM/getProbMarg.m stops at 100 unless options.cutoff names
        # another bound. A shorter table is not a coarser answer, it is a
        # TRUNCATED one, and it made this getter disagree with MATLAB and the
        # C++ on the length of the curve rather than on its values.
        if np.all(np.isfinite(N)):
            max_level = int(np.sum(N[np.isfinite(N)])) + 1
        else:
            cutoff = getattr(self.options, 'cutoff', None)
            max_level = 100
            if cutoff is not None:
                c = float(np.max(cutoff))
                if np.isfinite(c) and c > 0:
                    max_level = int(c)
        TN = np.atleast_2d(np.asarray(self.result.TN, dtype=float))

        # sn.proc is a compact descriptor dict in python ({'k','mu'}, {'rate'},
        # {'probs','rates'}), not MATLAB's {D0,D1} cell, so go through the
        # codebase's own converter rather than reading the entry positionally.
        from ...api.solvers.mam.handler import _extract_ph_for_phm1
        sigma, S = [], []
        for k in range(K):
            alpha, Tk = _extract_ph_for_phm1(sn, ist, k)
            if alpha is None:
                raise ValueError(
                    "getProb: class %d at station %d has no phase-type service "
                    "representation, so no QBD can be built." % (k, ist))
            # BUTOOLS IS WRITTEN AGAINST np.matrix, not ndarray: its queue
            # modules use `.I` for the inverse and `*` for the matrix product
            # throughout, so a plain array reaches `(-D0).I` and raises
            # AttributeError before any queue is analysed. Every other caller in
            # the tree wraps its arguments the same way (see
            # api/qsys/map_queues.py).
            sigma.append(np.matrix(np.asarray(alpha, dtype=float).reshape(1, -1)))
            S.append(np.matrix(np.asarray(Tk, dtype=float)))

        lambda_total = float(np.sum([TN[ist, k] for k in range(K)]))
        if not lambda_total > 0:
            raise ValueError("getProb: the station carries no throughput, so no QBD exists.")
        D_approx = [np.matrix([[-lambda_total]])]
        for k in range(K):
            D_approx.append(np.matrix([[TN[ist, k]]]))

        pdistr = np.abs(np.asarray(MMAPPH1FCFS(D_approx, sigma, S, 'ncDistr', max_level),
                                   dtype=float).flatten())
        ssum = pdistr.sum()
        if ssum > 0:
            pdistr = pdistr / ssum

        n_phases = max(s.shape[0] for s in S)
        avg_pie = np.zeros(n_phases)
        for k in range(K):
            exit_k = -S[k].sum(axis=1)
            D1_k = np.outer(exit_k, np.asarray(sigma[k]).flatten())
            piq = np.asarray(map_prob(S[k], D1_k), dtype=float).flatten()
            if piq.size == n_phases:
                avg_pie += piq * TN[ist, k] / lambda_total
        tot = avg_pie.sum()
        avg_pie = np.ones(n_phases) / n_phases if not tot > 0 or not np.isfinite(tot) \
            else avg_pie / tot

        levels = min(max_level, pdistr.size)
        return np.outer(pdistr[:levels], avg_pie)

    def getProbMarg(self, station: int, jobclass: int, state_m=None) -> np.ndarray:
        """Get marginal queue-length distribution at station for class.

        Args:
            station: Station index (0-based)
            jobclass: Job class index (0-based)
            state_m: Optional queue lengths to return (as MATLAB getProbMarg's STATE_M)

        Returns:
            Marginal probability vector P(n_ir) for n=0,1,2,...
        """
        _refuse_place(self.sn, 'getProbMarg')
        # Accept station and class objects, as getProbMarg of MVA and NC does: resolve to the 0-based indices used below.
        if not isinstance(station, (int, np.integer)):
            station = station.get_station_index0()
        if not isinstance(jobclass, (int, np.integer)):
            jobclass = jobclass.get_index0()
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import prob_via_jar
            return prob_via_jar(self, 'prob-marg', ist=station, jclass=jobclass, kind='vector', raw_station=True)
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import mam_prob_via_cpp
            ind = int(np.ravel(self.sn.stationToNode)[int(station)]) + 1
            return mam_prob_via_cpp(self, ind)['marginal'][int(jobclass)]
        return self._mam_prob_marg(int(station), int(jobclass), state_m)

    def _mam_prob_marg(self, ist: int, jobclass: int, state_m=None) -> np.ndarray:
        """Port of @SolverMAM/getProbMarg.m (0-based station and class).

        The CLASS law from MMAPPH1FCFS's ncDistr ('classes', jobclass), on the
        service PH rescaled to mean 1/(rate*nservers). A closed model reads the
        arrival stream as the Poisson MMAP at the station's class throughputs and
        truncates the class law at the class population, as the reference does; an
        open model superposes the Source's own arrival MAPs, marking each arrival
        with its class in proportion to the class rate. The reference's closed
        branch reads class 1's law whatever JOBCLASS is (no 'classes' argument);
        the requested class is read here, as the open branch and the JAR do.
        """
        from ...constants import GlobalConstants
        from ...api.mam.map_analysis import map_lambda, map_pie, map_scale, map_super
        from ...api.sn.proc_form import proc_to_map
        from ...lib.thirdparty.butools.queues import MMAPPH1FCFS
        from ...api.io.logging import line_warning

        sn = self.sn
        nodetype = [sn.nodetype[int(n)] for n in np.ravel(sn.stationToNode)]
        if ist >= sn.nstations:
            raise LineUnsupportedValueError('getProbMarg: station number exceeds the number of stations in the model.',
                                            error_id='LINE:input:Argument')
        if jobclass >= sn.nclasses:
            raise LineUnsupportedValueError('getProbMarg: job class index exceeds the number of classes in the model.',
                                            error_id='LINE:input:Argument')
        queue_stations = sum(1 for t in nodetype if t == NodeType.QUEUE)
        if queue_stations > 1:
            raise LineUnsupportedValueError(
                "getProbMarg is not supported for networks with multiple queues in SolverMAM. The MAM solver "
                "uses QBD (quasi-birth-death) analysis, which is fundamentally a single-queue method. Use "
                "SolverCTMC or SolverSSA for marginal probabilities in networks with multiple queues.",
                error_id='LINE:unsupported:Topology')
        if queue_stations == 0:
            raise LineUnsupportedValueError('getProbMarg: model does not contain any queue stations.',
                                            error_id='LINE:unsupported:Topology')
        if nodetype[ist] != NodeType.QUEUE:
            raise LineUnsupportedValueError(
                "getProbMarg in SolverMAM analyzes the queue station of the model; station %s is not a queue. "
                "Use SolverCTMC or SolverSSA for its probabilities." % sn.nodenames[int(np.ravel(sn.stationToNode)[ist])],
                error_id='LINE:unsupported:Topology')

        if self.result is None:
            self._ensureAvgResults()

        K = sn.nclasses
        N = np.asarray(sn.njobs, dtype=float).flatten()
        rates = np.atleast_2d(np.asarray(sn.rates, dtype=float))
        c_serv = float(np.ravel(np.asarray(sn.nservers, dtype=float))[ist])

        # Service laws, rescaled to mean 1/(rate*nservers); a class with no service
        # at the station is an immediate one (D0 = -Immediate, pie = 1).
        sigma, S = [], []
        for k in range(K):
            D0k, D1k = proc_to_map(sn.proc[ist][k]) if sn.proc[ist][k] is not None else (None, None)
            if D0k is None or np.any(np.isnan(np.asarray(D0k, dtype=float))):
                sigma.append(np.matrix([[1.0]]))
                S.append(np.matrix([[-GlobalConstants.Immediate]]))
                continue
            D0k, D1k = map_scale(np.asarray(D0k, dtype=float), np.asarray(D1k, dtype=float),
                                 1.0 / rates[ist, k] / c_serv)
            sigma.append(np.matrix(np.asarray(map_pie(D0k, D1k), dtype=float).reshape(1, -1)))
            S.append(np.matrix(np.asarray(D0k, dtype=float)))

        def _filter(P, msg):
            P = np.asarray(P, dtype=float)
            if state_m is None:
                return P
            idx = np.asarray(state_m, dtype=int).ravel()
            if idx.size and int(np.max(idx)) > P.size - 1:
                raise LineUnsupportedValueError('getProbMarg: ' + msg, error_id='LINE:input:Argument')
            return P[idx]

        if np.all(np.isfinite(N)):
            max_level = int(np.sum(N[np.isfinite(N)])) + 1
            TN = np.atleast_2d(np.asarray(self.result.TN, dtype=float))
            lambda_total = float(np.sum(TN[ist, :K]))
            if lambda_total < GlobalConstants.FineTol:
                P = np.zeros(max_level)
                P[0] = 1.0
                return _filter(P, 'Requested state exceeds maximum population.')
            if not N[jobclass] > 0:
                raise LineUnsupportedValueError('getProbMarg: invalid class index or zero population for class.',
                                                error_id='LINE:input:Argument')
            D = [np.matrix([[-lambda_total]])] + [np.matrix([[TN[ist, k]]]) for k in range(K)]
            pdistr = np.abs(np.asarray(MMAPPH1FCFS(D, sigma, S, 'ncDistr', max_level, 'classes', [jobclass + 1]),
                                       dtype=float).flatten())
            pdistr = pdistr / np.sum(pdistr)
            nk = int(N[jobclass])
            P = np.zeros(nk + 1)
            m = min(nk + 1, pdistr.size)
            P[:m] = pdistr[:m]
            P = P / np.sum(P)
            return _filter(P, 'Requested state exceeds maximum population for this class.')

        # Open model: the Source is found by node type (in a mixed model the
        # reference station of class 1 may be a Delay or a Queue).
        src = next(i for i, t in enumerate(nodetype) if t == NodeType.SOURCE)
        arr_maps = [None] * K
        arr_lambda = np.zeros(K)
        for k in range(K):
            entry = sn.proc[src][k]
            D0a, D1a = proc_to_map(entry) if entry is not None else (None, None)
            if D0a is None or np.any(np.isnan(np.asarray(D0a, dtype=float))):
                continue
            arr_maps[k] = (np.asarray(D0a, dtype=float), np.asarray(D1a, dtype=float))
            arr_lambda[k] = float(map_lambda(arr_maps[k][0], arr_maps[k][1]))
        total_lambda = float(np.sum(arr_lambda))
        if total_lambda < GlobalConstants.FineTol:
            P = np.zeros(100)
            P[0] = 1.0
            return _filter(P, 'Requested state exceeds maximum queue length.')
        # Superposition of the Source MAPs, each arrival marked with class k in
        # proportion to lambda_k; a class with no arrivals is the zero-rate MAP,
        # which leaves the superposition unchanged and gets a zero block.
        sup = None
        for k in range(K):
            if arr_maps[k] is None:
                continue
            sup = arr_maps[k] if sup is None else map_super(sup[0], sup[1], arr_maps[k][0], arr_maps[k][1])
        D = [np.matrix(sup[0])] + [np.matrix((arr_lambda[k] / total_lambda) * sup[1]) for k in range(K)]
        max_level = 100
        cutoff = getattr(self.options, 'cutoff', None)
        if cutoff is not None:
            cval = float(np.max(cutoff))
            if np.isfinite(cval) and cval > 0:
                max_level = int(cval)
        aggr_util = 0.0
        for k in range(K):
            if np.isfinite(rates[ist, k]) and rates[ist, k] > 0:
                aggr_util += arr_lambda[k] / (rates[ist, k] * c_serv)
        if aggr_util >= 1 - GlobalConstants.FineTol:
            line_warning('getProbMarg', 'System utilization %.2f%% is too high, distribution may be inaccurate.',
                         aggr_util * 100)
        pdistr = np.abs(np.asarray(MMAPPH1FCFS(D, sigma, S, 'ncDistr', max_level, 'classes', [jobclass + 1]),
                                   dtype=float).flatten())
        P = pdistr / np.sum(pdistr)
        return _filter(P, 'Requested state exceeds maximum queue length.')

    # =====================================================================
    # ADDITIONAL STANDARD ACCESSOR METHODS
    # =====================================================================

    def sample(self, node: int = 0, numEvents: int = 1000) -> np.ndarray:
        """Sample from state distribution (not supported for MAM).

        Raises:
            NotImplementedError: MAM is an analytical solver
        """
        raise LineUnsupportedError("sample() not supported for analytical MAM solver. Use SSA or CTMC instead.", error_id='LINE:unsupported:Analysis')

    def sampleAggr(self, node: int = 0, numEvents: int = 1000) -> np.ndarray:
        """Sample aggregated states (not supported for MAM).

        Raises:
            NotImplementedError: MAM is an analytical solver
        """
        raise LineUnsupportedError("sampleAggr() not supported for analytical MAM solver. Use SSA or CTMC instead.", error_id='LINE:unsupported:Analysis')

    def sampleSys(self, numEvents: int = 1000) -> np.ndarray:
        """Sample system states (not supported for MAM).

        Raises:
            NotImplementedError: MAM is an analytical solver
        """
        raise LineUnsupportedError("sampleSys() not supported for analytical MAM solver. Use SSA or CTMC instead.", error_id='LINE:unsupported:Analysis')

    def sampleSysAggr(self, numEvents: int = 1000) -> np.ndarray:
        """Sample aggregated system states (not supported for MAM).

        Raises:
            NotImplementedError: MAM is an analytical solver
        """
        raise LineUnsupportedError("sampleSysAggr() not supported for analytical MAM solver. Use SSA or CTMC instead.", error_id='LINE:unsupported:Analysis')

    def getProbAggr(self, node=None, state_a=None):
        """Not offered by SolverMAM, as in MATLAB NetworkSolver/getProbAggr."""
        raise LineUnsupportedError('getProbAggr is not supported by SolverMAM',
                                   error_id='LINE:unsupported:Analysis')

    def getProbSys(self):
        """Not offered by SolverMAM, as in MATLAB NetworkSolver/getProbSys."""
        raise LineUnsupportedError('getProbSys is not supported by SolverMAM',
                                   error_id='LINE:unsupported:Analysis')

    def getProbSysAggr(self):
        """Not offered by SolverMAM, as in MATLAB NetworkSolver/getProbSysAggr."""
        raise LineUnsupportedError('getProbSysAggr is not supported by SolverMAM',
                                   error_id='LINE:unsupported:Analysis')

    # =====================================================================
    # TRANSIENT METHODS (Not Supported - Steady-State Solver)
    # =====================================================================

    def getTranCdfRespT(self) -> List[Dict]:
        """Get transient response time CDF (not supported for MAM).

        Raises:
            NotImplementedError: MAM computes steady-state only
        """
        raise LineUnsupportedError("getTranCdfRespT() not supported for MAM. Use CTMC or simulation.", error_id='LINE:unsupported:Analysis')

    def getTranCdfPassT(self) -> List[Dict]:
        """Get transient passage time CDF (not supported for MAM).

        Raises:
            NotImplementedError: MAM computes steady-state only
        """
        raise LineUnsupportedError("getTranCdfPassT() not supported for MAM. Use FLD or simulation.", error_id='LINE:unsupported:Analysis')

    def getTranAvg(self, *args):
        """Get transient average metrics via QBD matrix exponentiation.

        Returns:
            Tuple of (QNt, UNt, TNt) where each is a nested list [M][K] of TranResult objects.
        """
        _refuse_place(self.sn, 'getTranAvg')
        from ...constants import TranResult
        from .algorithms.ldqbd_transient import solver_mam_ldqbd_transient
        from .algorithms.transient_qbd import (
            solver_mam_transient_qbd, transient_qbd_applicable)

        # Set up timespan defaults if needed
        sn = self.sn if self.sn is not None else self._get_network_struct(self.network)
        rates = np.asarray(sn.rates)
        min_rate = np.nanmin(rates[rates > 0]) if np.any(rates > 0) else 1.0

        if not hasattr(self.options, 'timespan') or self.options.timespan is None:
            self.options.timespan = [0, 30.0 / min_rate]
        elif np.isinf(self.options.timespan[0]) and np.isinf(self.options.timespan[1]):
            self.options.timespan = [0, 30.0 / min_rate]
        elif np.isinf(self.options.timespan[0]):
            self.options.timespan[0] = 0
        elif np.isinf(self.options.timespan[1]):
            self.options.timespan[1] = 30.0 / min_rate

        # Auto-select: correlated MAP arrival/service or non-Poisson arrival on a
        # single-server open queue uses the Laplace-domain transient QBD solver
        # on the true MAP blocks; otherwise use the libQBD/expm fast path.
        if transient_qbd_applicable(sn):
            Qt, Ut, Tt = solver_mam_transient_qbd(sn, self.options)
        else:
            # Convert non-Markovian to PH if needed
            from ...api.sn import sn_nonmarkov_toph
            sn = sn_nonmarkov_toph(sn, self.options)
            Qt, Ut, Tt = solver_mam_ldqbd_transient(sn, self.options)

        M = sn.nstations
        K = sn.nclasses

        QNt = [[None for _ in range(K)] for _ in range(M)]
        UNt = [[None for _ in range(K)] for _ in range(M)]
        TNt = [[None for _ in range(K)] for _ in range(M)]

        for i in range(M):
            for r in range(K):
                if Qt[i][r] is not None:
                    t_vals = Qt[i][r][:, 1]
                    QNt[i][r] = TranResult(t_vals, Qt[i][r][:, 0])
                    UNt[i][r] = TranResult(t_vals, Ut[i][r][:, 0])
                    TNt[i][r] = TranResult(t_vals, Tt[i][r][:, 0])

        return QNt, UNt, TNt

    def getCdfPassT(self) -> List[Dict]:
        """Get passage time CDF.

        For SolverMAM the passage time IS the response time: both come from the
        same solver_mam_passage_time call, so this delegates, as the JAR and the
        C++ CLI arms do.
        """
        _refuse_place(self.sn, 'getCdfPassT')
        return self.getCdfRespT()

    # =====================================================================
    # UNIFIED METRICS METHOD
    # =====================================================================


    # =====================================================================
    # CHAIN-LEVEL METHODS
    # =====================================================================

    def _get_chains(self) -> List[List[int]]:
        """Get chain-to-class mapping from network structure."""
        if hasattr(self.sn, 'chains') and self.sn.chains is not None:
            chains = []
            for c in range(self.sn.nchains if hasattr(self.sn, 'nchains') else 1):
                chain_classes = []
                for k in range(self.sn.nclasses):
                    if hasattr(self.sn.chains, '__getitem__'):
                        if self.sn.chains[c, k] > 0:
                            chain_classes.append(k)
                chains.append(chain_classes)
            return chains if chains else [[k for k in range(self.sn.nclasses)]]
        else:
            # Default: each class is its own chain
            return [[k] for k in range(self.sn.nclasses)]

    def getAvgChainTable(self) -> pd.DataFrame:
        """Get average metrics by chain as DataFrame."""
        QN, UN, RN, WN, AN, TN = self.getAvgChain()

        nstations, nchains = QN.shape

        raw_station_names = getattr(self.sn, 'nodenames', None) or [f'Station{i}' for i in range(nstations)]
        station_names = [raw_station_names[i] if i < len(raw_station_names) else f'Station{i}' for i in range(nstations)]
        chain_names = [f'Chain{c}' for c in range(nchains)]

        from ..base import build_avg_table
        from line_solver.indexed_table import IndexedTable
        df = build_avg_table(
            station_names, chain_names, QN, UN, RN, WN, AN, TN,
            col0_name='Station', col1_name='Chain', drop_empty=False,
        )
        return IndexedTable(df, copy=False)

    # =====================================================================
    # NODE-LEVEL METHODS
    # =====================================================================

    def getAvgNode(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Get average metrics per node.

        Unlike getAvg() which returns station-level metrics, this method
        returns node-level metrics including non-station nodes (e.g., Router/VSink).

        Returns:
            Tuple of (QNn, UNn, RNn, WNn, ANn, TNn) - node-level metrics
        """
        from ...api.sn.getters import sn_get_node_arvr_from_tput, sn_get_node_tput_from_tput

        if self.result is None:
            self._ensureAvgResults()

        TN = self.result.TN
        QN = self.result.QN
        UN = self.result.UN
        RN = self.result.RN

        sn = self.sn
        I = sn.nnodes
        M = sn.nstations
        R = sn.nclasses

        # Create TH (throughput handle) - indicates which station-classes have valid throughput
        TH = np.zeros_like(TN)
        TH[TN > 0] = 1.0

        # Compute node arrival rates and throughputs using helper functions
        # Pass AN=None to let sn_get_node_arvr_from_tput compute it properly
        # (including setting Source arrival rates to 0)
        ANn = sn_get_node_arvr_from_tput(sn, TN, TH, None)
        TNn = sn_get_node_tput_from_tput(sn, TN, TH, ANn)
        # MATLAB getAvgNode.m: ClassSwitch/Sink take each cache hit/miss class at the Cache's rate
        from ...api.sn.getters import _cache_downstream_arvr
        ANn, TNn = _cache_downstream_arvr(sn, ANn, TNn, TN, TH)

        # Initialize other node-level metrics
        QNn = np.zeros((I, R))
        UNn = np.zeros((I, R))
        RNn = np.zeros((I, R))
        WNn = np.zeros((I, R))

        # Copy station metrics to station nodes
        for ist in range(M):
            ind = sn.stationToNode[ist]
            if ind >= 0 and ind < I:
                QNn[ind, :] = QN[ist, :]
                UNn[ind, :] = UN[ist, :]
                RNn[ind, :] = RN[ist, :]
                WNn[ind, :] = RN[ist, :]

        return QNn, UNn, RNn, WNn, ANn, TNn

    def getAvgNodeTable(self) -> pd.DataFrame:
        """
        Get average metrics by node as DataFrame.

        Returns node-based results (one row per node per class) including
        non-station nodes like Router/VSink.

        Returns:
            pandas.DataFrame with columns: Node, JobClass, QLen, Util, RespT, ResidT, ArvR, Tput
        """
        QNn, UNn, RNn, WNn, ANn, TNn = self.getAvgNode()

        sn = self.sn
        class_names = list(sn.classnames) if hasattr(sn, 'classnames') and sn.classnames else []

        from ..base import build_node_avg_table
        df = build_node_avg_table(sn, class_names, QNn, UNn, RNn, WNn, ANn, TNn)

        if not self._table_silent:
            print(df.to_string(index=False))

        return df

    # getAvgSys comes from AvgResultsMixin, which owns both halves of the pair.
    getAvgSysTable = NetworkSolver.getAvgSysTable  # chain-level shared layout

    def _ensureAvgResults(self):
        if not self._lal_composition:
            return super()._ensureAvgResults()
        signature = (repr(self.model._model()), bool(getattr(self.model, 'source_truncated', False)), repr(self.options))
        if self.result is None or self._lal_signature != signature:
            self.runAnalyzer()

    def getAvgTable(self):
        if not self._lal_composition:
            return super().getAvgTable()
        self._ensureAvgResults()
        return self.result.state_table.copy()

    def getActTable(self):
        if not self._lal_composition:
            raise LineUnsupportedError('getActTable requires a LAL composition.', error_id='LINE:unsupported:Model')
        self._ensureAvgResults()
        return self.result.action_table.copy()

    get_act_table = getActTable
    act_table = getActTable
    GetActTable = getActTable
    getActT = getActTable
    actT = getActTable
    getActionTable = getActTable

    def getAvgAct(self, *action, mode=None):
        """Throughput of one LAL action (named as in SolverCTMC.getAvgAct)."""
        from ...lal.tables import act_value
        return act_value(getattr(self, '_lal_original', None) or self.model, self.getActTable(), *action, mode=mode)

    def getActAvg(self, actions):
        """Throughputs of several actions, each named as in ``getAvgAct``."""
        return [self.getAvgAct(*(a if isinstance(a, tuple) else (a,))) for a in actions]

    get_avg_act = getAvgAct
    get_act_avg = getActAvg

    def getQueueTable(self):
        """Queue measures only for unchanged structured LAL queue declarations."""
        if not self._lal_composition:
            raise LineUnsupportedError('getQueueTable requires a LAL composition.', error_id='LINE:unsupported:Model')
        self._ensureAvgResults()
        if hasattr(self.result, 'queue_measures'):
            return self.result.queue_measures.copy()
        from ...lal.core import passive_endpoints
        snapshot = self.model._model()
        events = {}
        for active, passive in snapshot.syncs:
            label = f'{active[0]}.{active[1]}'
            for endpoint in passive_endpoints(passive):
                events[endpoint] = label
        for active, passive in snapshot.min_syncs:
            label = f'{active[0][0]}.{active[0][1]}'
            for endpoint in (*active, *passive):
                events[endpoint] = label
        raw = getattr(self.result, 'raw_action_table', None)
        action_values = (raw if raw is not None else self.result.action_table).set_index('Action')['Throughput']
        rows = []
        for name, agent in snapshot.agents.items():
            info = agent.queue_info
            if info is None:
                continue
            state_rows = self.result.state_table[self.result.state_table.Agent == name]
            busy = occupancy = busy_servers = 0.0
            for row in state_rows.itertuples(index=False):
                tail = row.State.startswith('n_ge_')
                n = int(row.State[5:] if tail else row.State[2:])
                if not tail:
                    occupancy += n * row.Probability
                if n:
                    busy += row.Probability
                busy_servers += min(n, info['servers']) * row.Probability
            if agent.unbounded_queue:
                occupancy = (self.result.queue_means[name] if hasattr(self.result, 'queue_means')
                             else self.result.mean_level)
            arrivals = [events[(name, action)] for action in info['arrivals'] if (name, action) in events]
            departures = [events.get((name, action), f'{name}.{action}') for action in info['departures']]
            for action in info['service_inputs']:
                if (name, action) in events:
                    departures.append(events[(name, action)])
            # Every queue input/output appears at most once in a sync; retain
            # unique labels if a multiparty event supplies several endpoints.
            def throughput(labels):
                return float(sum(action_values[label] for label in dict.fromkeys(labels)))
            arrival_rate, departure_rate = throughput(arrivals), throughput(departures)
            response = occupancy/departure_rate if departure_rate > 0 else np.nan
            rows.append((name, float(occupancy), float(busy), float(busy_servers/info['servers']),
                         arrival_rate, departure_rate, float(response)))
        table = pd.DataFrame(rows, columns=['Agent', 'QLen', 'Busy', 'Util', 'ArvR', 'Tput', 'RespT'])
        table.attrs.update(method=self.result.method, exact=self.result.exact, truncated=self.result.truncated)
        return table

    get_queue_table = getQueueTable

    def getCompositionCapabilities(self):
        """Describe the LAL binding before solving, including runtime conditions."""
        if not self._lal_composition:
            raise LineUnsupportedError('Composition capabilities require a LAL composition.',
                                       error_id='LINE:unsupported:Model')
        ok, reason = self.supportsModelMethod(self.options.method)
        traffic_method = self.options.lal_traffic_method
        unbounded_count = sum(a.unbounded_queue for a in self.model._model().agents.values())
        has_unbounded = unbounded_count > 0
        jackson = False
        map_network = False
        parallel = False
        marked_network = False
        if unbounded_count > 1 or self.options.method in ('jackson', 'dec.source', 'parallelqbd', 'marked.thinning'):
            from .lal_jackson import recognize
            jackson = self.options.method not in ('dec.source', 'parallelqbd', 'marked.thinning') and recognize(self.model._model())[0] is not None
            if not jackson:
                from .lal_map_network import recognize as recognize_map
                from .lal_parallel_qbd import recognize as recognize_parallel
                parallel = (self.options.method not in ('dec.source', 'marked.thinning') and
                            self.options.lal_traffic_method in ('auto', 'exact') and
                            recognize_parallel(self.model._model())[0] is not None)
                if not parallel:
                    map_network = self.options.method not in ('parallelqbd', 'marked.thinning') and recognize_map(self.model._model())[0] is not None
                    marked_network = not map_network
        capability = {'solver': 'MAM', 'requested_method': self.options.method,
                'selected_method': ('jackson' if jackson else 'dec.source' if map_network else 'parallelqbd' if parallel else 'marked.thinning' if marked_network else 'infiniteqbd' if has_unbounded else
                                    ('reachableqbd' if self.options.method == 'reachableqbd' else 'finiteqbd')) if ok else None,
                'supported': ok, 'reason': reason,
                'exactness': ('approximate' if map_network or marked_network else 'conditional' if traffic_method in ('exact', 'auto') else 'approximate') if ok else None,
                'conditions': ['Events change the selected level by at most one.',
                               'The block system is numerically solvable.'] +
                              (['Routing is open and every queue is stable.'] if marked_network else
                               ['Routing is open and every queue is stable.'] if jackson or map_network or parallel else
                               ['The homogeneous phase process has one closed class and negative drift.'] if has_unbounded else
                               ['The Cartesian method requires a unique closed class; reachableqbd handles multiple classes.']),
                'transformations': ((['visit_thinning', 'poisson_feedback_if_needed'] if marked_network else
                                     ['native_queue_decomposition'] if map_network else []) +
                                    ([] if traffic_method == 'exact' else [traffic_method])),
                'limits': {'phases': self.options.lal_max_phases, 'states': self.options.lal_max_states},
                'measures': ['agent-state probabilities', 'labelled action throughputs',
                             'structured queue occupancy, utilization and throughput'],
                'unavailable': (['queue-state distributions', 'convergence certificate'] if map_network or marked_network else
                                ['joint queue-state distribution'] if parallel else
                                [] if traffic_method == 'exact' else
                                ['original source phase probabilities if fitted',
                                 'original source internal action throughputs if fitted'])}
        signature = (repr(self.model._model()), bool(getattr(self.model, 'source_truncated', False)), repr(self.options))
        if ok and self.result is not None and self._lal_signature == signature:
            capability['selected_method'] = self.result.method
            capability['exactness'] = 'exact' if self.result.exact else 'approximate'
            capability['fallback_reason'] = getattr(self.result, 'fallback_reason', None)
            if self.result.method in ('dec.source', 'marked.thinning'):
                capability['unavailable'] = ['queue-state distributions', 'convergence certificate']
                capability['unavailable'].extend(f'{name} phase probabilities' for name in
                                                 getattr(self.result, 'unavailable_clock_phases', ()))
                capability['unavailable'].extend(f'{name} busy probability' for name in
                                                 getattr(self.result, 'unavailable_busy_probabilities', ()))
            elif self.result.method == 'parallelqbd':
                capability['unavailable'] = ['joint queue-state distribution']
            elif getattr(self.result, 'traffic', None) and self.result.traffic.get('exact') is False:
                capability['unavailable'] = ['original source phase probabilities if fitted',
                                             'original source internal action throughputs if fitted']
            else:
                capability['unavailable'] = []
            if self.result.method == 'marked.thinning':
                capability['transformations'] = ['visit_thinning', 'poisson_feedback_if_needed']
            if getattr(self.result, 'phase_dependent_routing', ()):
                capability['transformations'].append('mean_service_routing_probabilities')
            if getattr(self.result, 'correlated_service_reset', ()):
                capability['transformations'].append('independent_ph_service')
        return capability

    get_composition_capabilities = getCompositionCapabilities

    def getMAMDiagnostics(self, *, compare_ctmc=False, max_states=1000):
        """Return LAL MAM diagnostics and optionally compare with finite CTMC."""
        if not self._lal_composition:
            raise LineUnsupportedError('MAM composition diagnostics require a LAL composition.',
                                       error_id='LINE:unsupported:Model')
        self._ensureAvgResults()
        result = self.result
        diagnostics = {'method': result.method, 'exact': result.exact, 'truncated': result.truncated,
                       'residual': result.residual, 'residual_kind': getattr(result, 'residual_kind', 'stationary_balance'),
                       'fallback_reason': getattr(result, 'fallback_reason', None),
                       'traffic': result.traffic, 'approximation': getattr(result, 'approximation', None),
                       'converged': getattr(result, 'converged', None),
                       'phase_dependent_routing': getattr(result, 'phase_dependent_routing', ()),
                       'correlated_service_reset': getattr(result, 'correlated_service_reset', ()),
                       'unavailable_clock_phases': getattr(result, 'unavailable_clock_phases', ()),
                       'unavailable_busy_probabilities': getattr(result, 'unavailable_busy_probabilities', ()),
                       'native_time_scale': getattr(result, 'native_time_scale', None),
                       'native_time_scales': getattr(result, 'native_time_scales', None),
                       'poissonised_visit_excess': getattr(result, 'poissonised_visit_excess', {}),
                       'native_internal_fitting': getattr(result, 'native_internal_fitting', None)}
        if compare_ctmc:
            if any(a.unbounded_queue for a in self.model._model().agents.values()):
                raise LineUnsupportedError('CTMC comparison requires a finite composition.',
                                           error_id='LINE:unsupported:Model')
            from ...lal.ctmc import solve_composition
            reference = solve_composition(self.model, max_states=max_states)
            states = result.state_table.merge(reference.state_table, on=['Agent', 'State'], suffixes=('_mam', '_ctmc'))
            actions = result.action_table.merge(reference.action_table, on='Action', suffixes=('_mam', '_ctmc'))
            states['AbsoluteError'] = (states.Probability_mam - states.Probability_ctmc).abs()
            actions['AbsoluteError'] = (actions.Throughput_mam - actions.Throughput_ctmc).abs()
            diagnostics['ctmc_comparison'] = {'states': states, 'actions': actions,
                                              'max_state_error': float(states.AbsoluteError.max()),
                                              'max_action_error': float(actions.AbsoluteError.max()),
                                              'compared_state_rows': int(states.AbsoluteError.notna().sum()),
                                              'unavailable_state_rows': int(states.AbsoluteError.isna().sum()),
                                              'compared_action_rows': int(actions.AbsoluteError.notna().sum()),
                                              'unavailable_action_rows': int(actions.AbsoluteError.isna().sum()),
                                              'reference_states': len(reference.states)}
        return diagnostics

    get_mam_diagnostics = getMAMDiagnostics

    def getAvg(self):
        if self._lal_composition:
            raise LineUnsupportedError('Use getAvgTable() and getActTable() for LAL composition results.',
                                       error_id='LINE:unsupported:Metric')
        return super().getAvg()

    def getMAMResult(self):
        """Intermediate quantities of the matrix-analytic analysis of a
        single-queue model, in addition to the mean performance measures
        returned by getAvg.

        Mean values alone hide the objects the method is actually built on, so
        a matrix-analytic result cannot be inspected, taught, or checked
        against a published derivation. This accessor returns them.

        For a BMAP (or MAP) arrival stream feeding an exponential single server
        the result is that of qsys_bmapm1 and carries the M/G/1-type
        quantities: the phase-process stationary vectors theta and alpha, the
        randomized blocks A0, A1, B0 and Bk, the matrix G, the drift, the
        measured decay rate and the level probabilities.

        For a retrial station the result is that of qsys_bmapphnn_retrial and
        carries the orbit-level stationary distribution together with the
        truncation level and its residual.
        """
        if self._lal_composition:
            self._ensureAvgResults()
            return self.result
        _refuse_place(self.sn, 'getMAMResult')
        from ...api.qsys.retrial import qsys_is_retrial, solver_mam_retrial
        from ...api.qsys.bmapm1 import qsys_bmapm1
        from ...api.sn.network_struct import NodeType

        sn = self.sn

        # A retrial station carries its own engine, whose result object already
        # exposes the orbit-level internals.
        is_retrial, _ = qsys_is_retrial(sn)
        if is_retrial:
            options = dict(self.options) if isinstance(self.options, dict) else {}
            options['verbose'] = False
            return solver_mam_retrial(sn, options)[-1]

        # Otherwise: BMAP/MAP arrivals into a single exponential server.
        source_idx = None
        queue_idx = None
        for ist in range(sn.nstations):
            node_idx = int(sn.stationToNode[ist])
            if sn.nodetype[node_idx] == NodeType.SOURCE:
                source_idx = ist
            elif sn.nodetype[node_idx] == NodeType.QUEUE:
                if queue_idx is None:
                    queue_idx = ist
                else:
                    raise ValueError('getMAMResult exposes the matrix-analytic '
                                     'internals of a single-queue model only.')
        if source_idx is None or queue_idx is None:
            raise LineUnsupportedValueError('getMAMResult requires an open model with one '
                             'Source and one Queue.', error_id='LINE:unsupported:Structure')
        if sn.nclasses > 1:
            raise LineUnsupportedValueError('getMAMResult exposes the matrix-analytic internals '
                             'of a single-class model only.', error_id='LINE:unsupported:MultiClass')
        if int(sn.nservers[queue_idx]) != 1:
            raise LineUnsupportedValueError('getMAMResult requires a single-server queue.', error_id='LINE:unsupported:MultiServer')

        from ...api.qsys.retrial import _proc_to_d0d1
        arrival_proc = sn.proc[source_idx][0]
        if isinstance(arrival_proc, dict):
            arrival_proc = _proc_to_d0d1(arrival_proc)
        if arrival_proc is None or not isinstance(arrival_proc, (list, tuple)) \
                or len(arrival_proc) < 2:
            raise ValueError('The arrival process has no Markovian (D0,D1,...) '
                             'representation.')

        service_proc = sn.proc[queue_idx][0]
        if isinstance(service_proc, dict):
            service_proc = _proc_to_d0d1(service_proc)
        if service_proc is None or np.atleast_2d(service_proc[0]).shape[0] != 1:
            raise ValueError('getMAMResult exposes the M/G/1-type internals for '
                             'exponential service only; the queue has a '
                             'multi-phase service process.')
        mu = -float(np.atleast_2d(service_proc[0])[0, 0])

        return qsys_bmapm1([np.atleast_2d(Dk) for Dk in arrival_proc], mu)

    get_mam_result = getMAMResult

    # =====================================================================
    # ALIASES (PascalCase for MATLAB compatibility)
    # =====================================================================

    GetAvg = NetworkSolver.getAvg
    GetAvgChainTable = getAvgChainTable
    GetAvgNode = getAvgNode
    GetAvgNodeTable = getAvgNodeTable
    GetAvgSysTable = getAvgSysTable  # GetAvgSys comes from AvgResultsMixin
    GetCdfRespT = getCdfRespT
    GetPerctRespT = getPerctRespT
    GetProb = getProb
    GetProbMarg = getProbMarg
    GetTranAvg = getTranAvg

    # Node-chain specific aliases

    # Short aliases (MATLAB compatibility)
    aNT = getAvgNodeTable
    aCT = getAvgChainTable
    aST = getAvgSysTable
    nodeAvgT = getAvgNodeTable
    chainAvgT = getAvgChainTable
    sysAvgT = getAvgSysTable

    # Snake case aliases
    avg_node_table = getAvgNodeTable
    avg_chain_table = getAvgChainTable
    avg_sys_table = getAvgSysTable
    run_analyzer = runAnalyzer
    cdf_resp_t = getCdfRespT
    perct_resp_t = getPerctRespT
    list_valid_methods = listValidMethods
    list_lal_methods = listLALMethods
    default_options = defaultOptions


__all__ = [
    'SolverMAM',
    'SolverMAMOptions',
    'MAMResult',
]

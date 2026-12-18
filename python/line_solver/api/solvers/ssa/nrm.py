"""
Dedicated Next-Reaction Method (NRM) SSA solver.

Native Python port of the JAR `Solver_ssa_nrm` / `Solver_ssa_nrm_space`
handlers and their analyzers (`Solver_ssa_analyzer_nrm`,
`Solver_ssa_analyzer_nrm_space`).

The direct method (`solver_ssa_nrm`) runs Gibson & Bruck's original
Next-Reaction Method using an indexed min-heap of absolute firing times and
computes the steady-state performance indices directly during the run. It
supports INF, EXT, PS, DPS, GPS, PSPRIO, DPSPRIO, GPSPRIO, FCFS and LCFS
scheduling. FCFS/LCFS stations are simulated with an ordered per-node buffer
so that the service rate is proportional to the jobs actually in service.

Port from: java/src/main/java/jline/solvers/ssa/handlers/Solver_ssa_nrm.java
"""

import math
import numpy as np
from collections import deque
from typing import List, Optional, Tuple

from ....constants import GlobalConstants, PollingType
# Import the enums from the same module the NetworkStruct uses, so that the
# SchedStrategy / NodeType members compare equal to sn.sched / sn.nodetype.
from ...sn import SchedStrategy, NodeType, sn_region_members
from ...state import toMarginalAggr
from ...state.polling import polling_info, polling_next, polling_budget, polling_require_ph
from .handler import SolverSSAOptions, SolverSSAReturn
from ....lang.base import ReplacementStrategy
from line_solver import _timeutil
from line_solver.api.io.errors import (LineInputError, LineInternalError, LineUnsupportedError, LineUnsupportedValueError,
                                       LineNumericalError)


class _WallClock:
    """options.timeout for the NRM sampling loops (see line_solver._timeutil).

    ``expired(n)`` consults the shared deadline stack once every 1024 samples; once it fires the
    loop breaks and the statistics gathered so far are returned, with ``timedOut`` set from this
    latch. The budget is armed by the solver's runAnalyzer, or by the API entry points below when
    they are called directly; the solver warns once.
    """

    def __init__(self, options=None):
        self.fired = False

    def expired(self, n):
        if self.fired:
            return True
        if n == 0 or (n % _timeutil.STRIDE):
            return False
        if _timeutil.exceeded():
            self.fired = True
        return self.fired


def _np_get(npm, key, default=None):
    """Read field KEY from a cache nodeparam, which may be a dict or an object."""
    if npm is None:
        return default
    if isinstance(npm, dict):
        return npm.get(key, default)
    return getattr(npm, key, default)


# =============================================================================
# Indexed min-heap (mirror of jline.util.IndexedMinHeap)
# =============================================================================
class IndexedMinHeap:
    """
    A min-heap over a fixed set of integer keys 0..n-1, each associated with a
    double priority. Supports O(log n) update of any key by index and O(1) peek
    at the minimum. Keys are reaction indices, priorities are absolute firing
    times tau_k.
    """

    def __init__(self, n: int):
        self.n = n
        self.heap = list(range(n))   # heap[pos] = reaction index at position pos
        self.pos = list(range(n))    # pos[k]    = position of reaction k in heap
        self.key = [float('inf')] * n  # key[k]   = priority of reaction k

    def peek_min(self) -> int:
        """Return the index of the reaction with the smallest key. O(1)."""
        return self.heap[0]

    def peek_min_key(self) -> float:
        """Return the smallest key value. O(1)."""
        return self.key[self.heap[0]]

    def update(self, k: int, new_key: float) -> None:
        """Update the priority of reaction k and restore heap order. O(log n)."""
        self.key[k] = new_key
        self._sift_up(self.pos[k])
        self._sift_down(self.pos[k])

    def get_key(self, k: int) -> float:
        """Read the current priority of reaction k. O(1)."""
        return self.key[k]

    def build_heap(self) -> None:
        """Establish heap order after bulk-writing key[]. O(n)."""
        for p in range(self.n // 2 - 1, -1, -1):
            self._sift_down(p)

    def _swap(self, i: int, j: int) -> None:
        self.heap[i], self.heap[j] = self.heap[j], self.heap[i]
        self.pos[self.heap[i]] = i
        self.pos[self.heap[j]] = j

    def _sift_up(self, p: int) -> None:
        while p > 0:
            parent = (p - 1) // 2
            if self.key[self.heap[parent]] > self.key[self.heap[p]]:
                self._swap(parent, p)
                p = parent
            else:
                break

    def _sift_down(self, p: int) -> None:
        while True:
            smallest = p
            l = 2 * p + 1
            r = 2 * p + 2
            if l < self.n and self.key[self.heap[l]] < self.key[self.heap[smallest]]:
                smallest = l
            if r < self.n and self.key[self.heap[r]] < self.key[self.heap[smallest]]:
                smallest = r
            if smallest != p:
                self._swap(p, smallest)
                p = smallest
            else:
                break


# =============================================================================
# Phase slot map
#
# The state vector counts jobs per (node, class, PHASE) rather than per
# (node, class), so that phase-type service is represented exactly instead of
# being collapsed onto its mean rate. Phase counts differ per (station, class)
# via sn.phasessz, hence the explicit offset map rather than arithmetic on R.
#
# The layout is chosen so that a single-phase model is bit-for-bit the old one:
# with nph == 1 everywhere, ph_off[ind, r] == ind*R + r and therefore
# slot(ind, r, 0) == ind*R + r, exactly the flat class index the engine used
# before. Every exponential model must reproduce its previous results, which is
# the self-check for this generalization.
# =============================================================================
class _Smap:
    """
    Reverse map from a state index to its (node, class, phase), plus the
    forward offsets.

    Every consumer that used to decode a state index arithmetically
    (pos // R, pos % R) must go through this instead: with unequal phase counts
    the flat arithmetic no longer identifies the node.
    """

    __slots__ = ('node', 'cls', 'phase', 'ph_off', 'nph', 'R', 'NS', 'expanded',
                 '_cls_slice', '_node_slice')

    def __init__(self, sn, I: int, R: int):
        nph = np.ones((I, R), dtype=int)
        for ind in range(I):
            if sn.isstation[ind]:
                ist = int(sn.nodeToStation[ind])
                for r in range(R):
                    nph[ind, r] = max(1, int(sn.phasessz[ist, r]))
        ph_off = np.zeros((I, R), dtype=int)
        NS = 0
        for ind in range(I):
            for r in range(R):
                ph_off[ind, r] = NS
                NS += int(nph[ind, r])
        self.nph = nph
        self.ph_off = ph_off
        self.R = R
        self.NS = NS
        self.expanded = NS > I * R      # False for a purely exponential model
        self.node = np.zeros(NS, dtype=int)
        self.cls = np.zeros(NS, dtype=int)
        self.phase = np.zeros(NS, dtype=int)
        for ind in range(I):
            for r in range(R):
                for kk in range(int(nph[ind, r])):
                    self.node[ph_off[ind, r] + kk] = ind
                    self.cls[ph_off[ind, r] + kk] = r
                    self.phase[ph_off[ind, r] + kk] = kk
        # The slices are fixed once the phase layout is: they are read once per
        # class per enabled transition per step, which made rebuilding a slice
        # object the third hottest line in the engine. Built once here instead.
        self._cls_slice = [[slice(int(ph_off[ind, r]), int(ph_off[ind, r] + nph[ind, r]))
                            for r in range(R)] for ind in range(I)]
        r_last = R - 1
        self._node_slice = [slice(int(ph_off[ind, 0]),
                                  int(ph_off[ind, r_last] + nph[ind, r_last]))
                            for ind in range(I)]

    def node_slots(self, ind: int) -> slice:
        """
        Every state slot of node ind. The slots of a node are contiguous by
        construction (the offsets run node-major, then class, then phase), so
        the whole node is one slice.
        """
        return self._node_slice[ind]

    def class_slots(self, ind: int, r: int) -> slice:
        """The state slots holding the phases of class r at node ind."""
        return self._cls_slice[ind][r]


def _class_counts(X, smap: _Smap, ind: int) -> np.ndarray:
    """
    Per-class populations at node ind, summing each class over its phases. The
    scheduling rate laws are class-level: they are unchanged by phase
    expansion, and only the per-phase share (see _kir_frac) is layered on top.
    """
    R = smap.R
    npop = np.zeros(R)
    slots = smap._cls_slice[ind]
    for r in range(R):
        sl = slots[r]
        # an exponential class owns one slot; np.sum over it costs more than
        # the read itself, and this runs once per class per transition
        npop[r] = float(X[sl.start]) if sl.stop - sl.start == 1 else float(X[sl].sum())
    return npop


def _class_pop(X, smap: _Smap, ind: int, r: int) -> float:
    """Population of class r at node ind, summed over its phases."""
    sl = smap._cls_slice[ind][r]
    if sl.stop - sl.start == 1:
        return float(X[sl.start])
    return float(X[sl].sum())


def _kir_frac(X, slot: int, smap: _Smap, ind: int, r: int) -> float:
    """
    Share of its class that the job population in one phase represents: kir/nir.

    The class-level rate law is split across the class's phases in this ratio,
    which is exactly how State.afterEventStation writes every phase-aware case
    (e.g. DPS uses (kir/nir) * [class share]). For a single-phase class this is
    1 whenever the class is present, so an exponential model is unaffected.
    """
    sl = smap._cls_slice[ind][r]
    nir = float(X[sl.start]) if sl.stop - sl.start == 1 else float(X[sl].sum())
    if nir <= 0:
        return 0.0
    return float(X[slot]) / nir


def _entry_probs(sn, jnd: int, s: int, nphjs: int) -> np.ndarray:
    """
    Entry-phase distribution of a class-s job arriving at node jnd: pie of its
    service process there. A non-station node, or a station whose process is
    absent (a disabled class), has a single phase entered with probability 1.
    """
    pentry = np.zeros(nphjs)
    if nphjs <= 1:
        pentry[0] = 1.0
        return pentry
    ist = int(sn.nodeToStation[jnd])
    p = np.atleast_1d(np.asarray(sn.pie[ist][s], dtype=float)).ravel()
    if p.size == 0 or np.all(np.isnan(p)) or float(np.nansum(p)) <= 0:
        # no entry distribution declared: enter the first phase
        pentry[0] = 1.0
        return pentry
    take = min(nphjs, p.size)
    pentry[:take] = p[:take]
    return pentry / float(np.sum(pentry))


# ordered-buffer policies share the departure rate law; differ only in promotion / arrival rule (LCFSPR); see _pick_from_buffer, _is_preemptive.
_BUFFERED_SCHED = (SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO,
                   SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT,
                   SchedStrategy.LCFSPR)

# Of those, the policies whose state keeps the buffer as per-class counts rather
# than as an ordered list of class ids (State.fromMarginalAndRunning).
_COUNT_BUFFERED_SCHED = (SchedStrategy.SIRO, SchedStrategy.SEPT, SchedStrategy.LEPT)

# preemptive arrival displaces the incumbent into the buffer; LCFSPI is deliberately absent (unsupported by SolverSSA/SolverCTMC).
_PREEMPTIVE_SCHED = (SchedStrategy.LCFSPR,)

# PAS/OI keep the full ordered list (no server/buffer split), oldest-first; sn.sched normalizes OI to PAS so one code path covers both.
_LIST_SCHED = (SchedStrategy.PAS,)

# list-based stations seed their initial buffer the same way as count-based ones, despite differing rate laws.
_INIT_BUFFERED_SCHED = _BUFFERED_SCHED + _LIST_SCHED

# Scheduling policies supported by the NRM solver.
_ALLOWED_SCHED = (
    SchedStrategy.INF, SchedStrategy.EXT, SchedStrategy.PS,
    SchedStrategy.LPS, SchedStrategy.DPS, SchedStrategy.GPS,
    SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO,
    SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO,
    SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT,
    SchedStrategy.LCFSPR, SchedStrategy.PAS, SchedStrategy.POLLING,
)


def _nrm_eligible(sn) -> bool:
    """True when the NRM engine can run this model, matching the explicit
    ``method='nrm'`` gate: every station scheduling in ``_ALLOWED_SCHED`` and
    every per-feature guard (FCR, routing, balking/reneging, phase-type service,
    cache). The NRM simulates open and closed models alike; it only lacks
    Fork/Join node handling, so those are excluded. Used to prefer the NRM on the
    ``default`` and ``parallel`` dispatch paths so they match the engine's real
    capability rather than always running the serial engine.
    """
    def _sched(ist):
        return sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]
    if not all(_sched(ist) in _ALLOWED_SCHED for ist in range(sn.nstations)):
        return False
    from ...sn import sn_has_fork_join, sn_polling_extension
    if sn_has_fork_join(sn):
        return False
    # a polling table, load-dependent order or visit timer has no reaction form
    if sn_polling_extension(sn):
        return False
    # Immediate feedback keeps the fed-back job on the server it just used, which
    # the serial engine expresses through after_event's no_promote arc and the NRM
    # through _update_buffers (_is_immfeed_self_loop: a START without promotion).
    # An explicit method='nrm' runs it (nrm_supports, the GATE, does not test
    # this); 'default' and 'parallel' keep PREFERRING the serial engine for it,
    # as in MATLAB and C++ (decision of 2026-12-06).
    if _immfeed_effective(sn):
        return False
    # True-BAS held jobs (_Bas) are carried by an explicit 'nrm', but 'default' and
    # 'parallel' keep preferring the serial engine for them (decision of 2026-12-06).
    if _bas_declared(sn):
        return False
    return (_fcr_nrm_ok(sn) and _impatience_nrm_ok(sn)
            and _phase_nrm_ok(sn) and _cache_nrm_ok(sn) and _gd_nrm_ok(sn)
            and _reply_nrm_ok(sn) and _sdr_nrm_ok(sn) and _firingdep_nrm_ok(sn)
            and _orbitext_nrm_ok(sn))


def _immfeed_effective(sn) -> bool:
    """Whether immediate feedback can actually fire anywhere in this model.

    THE RAW MATRIX IS THE WRONG QUESTION. ``JobClass.setImmediateFeedback``
    marks a class at EVERY station, so ``any(sn.immfeed)`` is true of a model
    in which no job can ever return to the server it just left, and reading it
    here pushed such a model off the NRM for a feature that does nothing in it.
    ``sn_has_immfeed`` is the effective test -- declared AND a self-loop into
    that (station, class) in ``sn.rt`` -- and is what MATLAB's
    ``ssa_nrm_guards`` and C++'s ``has_immediate_feedback()`` ask.
    """
    from ...sn import sn_has_immfeed
    return bool(sn_has_immfeed(sn))


def nrm_supports(sn):
    """The same tests as ``_nrm_eligible``, read as a sentence.

    ONE PREDICATE, TWO CALLERS. ``_nrm_eligible`` answers the dispatch's
    question (may I PREFER the NRM?), and nothing answered the gate's (may I
    OFFER the name at all?), so ``findSolver`` reported ``ssa.nrm`` runnable on
    every model and an explicit ``SolverSSA(model,'nrm')`` then raised from the
    analyzer on the very models this test already excluded.

    Returns ``(True, '')`` when the NRM can run the model, else ``(False,
    reason)`` naming the offending construct.
    """
    def _sched(ist):
        return sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]
    for ist in range(sn.nstations):
        if _sched(ist) not in _ALLOWED_SCHED:
            return False, ("The 'nrm' engine has no reaction form for the %s discipline at "
                           "station %d. Use method='serial'." % (_sched(ist), ist))
    from ...sn import sn_polling_extension
    pext = sn_polling_extension(sn)
    if pext:
        return False, ("The 'nrm' engine has no reaction form for the %s polling extension. "
                       "Use options.method='serial'." % pext)
    from ...sn import sn_has_fork_join
    if sn_has_fork_join(sn):
        return False, ("The 'nrm' engine has no Fork/Join node handling. "
                       "Use method='serial'.")
    if not _gd_nrm_ok(sn):
        return False, ("The 'nrm' engine builds each reaction propensity from one station's "
                       "population slice, so it cannot evaluate a global (Whittle) scaling "
                       "handle. Use method='serial'.")
    if not _fcr_nrm_ok(sn):
        return False, ("The 'nrm' engine cannot evaluate this finite capacity region rule. "
                       "Use method='serial'.")
    if not _impatience_nrm_ok(sn):
        return False, ("The 'nrm' engine abandons at the aggregate rate (waiting count)*mu, "
                       "exact only for memoryless patience, and evaluates only QUEUE_LENGTH "
                       "balking. Use method='serial'.")
    if not _phase_nrm_ok(sn):
        return False, ("The 'nrm' engine expands non-exponential service exactly only where "
                       "every job present is in service; this model buffers it under a "
                       "discipline whose in-service phase multiset it does not record. "
                       "Use method='serial'.")
    if not _cache_nrm_ok(sn):
        return False, ("The 'nrm' engine cannot reproduce this cache configuration. "
                       "Use method='serial'.")
    if not _sdr_nrm_ok(sn):
        return False, ("The 'nrm' engine draws destinations from the static routing table, so it "
                       "cannot evaluate state-dependent (SDR) routing. Use method='serial'.")
    if not _orbitext_nrm_ok(sn):
        return False, ("The 'nrm' engine has no reaction form for non-persistent retrial "
                       "customers (set_orbit_persistence) or orbital search (set_orbital_search). "
                       "Use method='serial'.")
    if not _bas_nrm_ok(sn):
        return False, ("The 'nrm' engine reads the in-service count of a true-BAS blocking "
                       "station as population minus waiting, which an order-independent (PAS) "
                       "station does not keep. Use method='serial'.")
    # A marking-dependent firing rate runs in the SPN run loop (rec.gdep), so it
    # no longer withholds the name; _nrm_eligible still keeps 'default' on the
    # serial engine for it (a preference, not a gate).
    return True, ''


def _orbitext_nrm_ok(sn) -> bool:
    """True when no station has non-persistent retrial customers
    (set_orbit_persistence) or orbital search (set_orbital_search). The NRM's
    retrial reactions only model a persistent orbit with an idle freed server,
    so such a model runs on the serial engine (MATLAB ssa_nrm_guards.orbitext)."""
    ojp = getattr(sn, 'orbitJoinProb', None)
    opp = getattr(sn, 'orbitPersistProb', None)
    osp = getattr(sn, 'orbitSearchProb', None)
    if ojp is not None and np.size(ojp) > 0 and np.any(np.asarray(ojp) < 1):
        return False
    if opp is not None and np.size(opp) > 0 and np.any(np.asarray(opp) < 1):
        return False
    if osp is not None and np.size(osp) > 0 and np.any(np.asarray(osp) > 0):
        return False
    return True


def _bas_declared(sn) -> bool:
    """True when some station is the blocking side of a true-BAS relation
    (sn.isbasblocking, or the declaration read directly for an unrefreshed struct)."""
    from ...state.ctmc_ssg import _declares_blocked_marker
    for ind in range(int(sn.nnodes)):
        if bool(sn.isstation[ind]) and _declares_blocked_marker(sn, ind)[0]:
            return True
    return False


def _bas_nrm_ok(sn) -> bool:
    """True when the NRM can carry the true-BAS held jobs of this model (_Bas): every
    blocking station keeps a waiting buffer the free-share rate can read. A blocking
    station under an order-independent (PAS) discipline keeps its whole ordered list
    instead, so its in-service count is not population minus waiting and the model
    runs on the serial engine. Polling and round-robin BAS stations are refused when
    the struct is compiled (_populate_isbasblocking)."""
    from ...state.ctmc_ssg import _declares_blocked_marker
    for ind in range(int(sn.nnodes)):
        if bool(sn.isstation[ind]) and _declares_blocked_marker(sn, ind)[0]:
            if _is_list_sched(ind, sn):
                return False
    return True


def _reply_nrm_ok(sn) -> bool:
    """True when no synchronous call (REPLY signal) holds a server anywhere. Not a
    gate: an explicit 'nrm' carries the hold (_Rep), and this predicate only keeps
    'default' and 'parallel' preferring the serial engine for such a model, as in
    MATLAB and C++ (decision of 2026-12-06)."""
    rb = getattr(sn, 'replyblock', None)
    return rb is None or not np.any(np.asarray(rb) > 0)


def _sdr_nrm_ok(sn) -> bool:
    """True when no node routes by state-dependent (SDR) routing. setStateDepRouting draws the
    destination from the state through sn.rtfun, which the serial engine evaluates on every
    departure; the NRM's routing draw reads the static rtnodes, so an SDR node would be simulated as
    plain probabilistic routing (MATLAB ssa_nrm_guards.sdr)."""
    routing = getattr(sn, 'routing', None)
    if routing is None:
        return True
    from ....constants import RoutingStrategy
    sdr = int(RoutingStrategy.SDR.value)
    for v in np.asarray(routing, dtype=object).ravel():
        if v is None:
            continue
        # by NAME for an enum member: line_solver.lang.base and line_solver.constants carry two
        # RoutingStrategy classes, and the raw integer is only meaningful for the constants one
        if hasattr(v, 'name'):
            if v.name == 'SDR':
                return False
        elif int(v) == sdr:
            return False
    return True


def _firingdep_declared(sn) -> bool:
    """True when a transition mode of a non-fluid net carries a marking-dependent
    firing rate. Not a refusal: ``_nrm_eligible`` reads it so that ``default``
    and ``parallel`` keep the serial engine for such a net, as in MATLAB and C++."""
    from ...sn.fluid_places import sn_has_fluid_places
    if sn_has_fluid_places(sn):
        return False
    for ind in range(sn.nnodes):
        if sn.nodetype[ind] != NodeType.TRANSITION:
            continue
        tp = sn.nodeparam[ind]
        fd = getattr(tp, 'firingdep', None) if not isinstance(tp, dict) else tp.get('firingdep', None)
        if fd and any(g is not None for g in fd):
            return True
    return False


def _spn_nrm_readable(sn) -> bool:
    """Whether the NRM SPN path's reaction builder can read this net.

    It builds one constant-rate reaction per timed mode and per Source arrival,
    so it has no form for a non-exponential timed firing, a non-exponential
    Source arrival into a Place, a Source that reaches no Place, or an infinite
    initial marking. Mirrors the ``spn`` field of MATLAB ssa_nrm_guards.m.
    """
    from ....constants import ProcessType
    exp_id = int(ProcessType.EXP.value)
    R = sn.nclasses
    if not any(sn.nodetype[i] == NodeType.TRANSITION for i in range(sn.nnodes)):
        return True
    rtnodes = np.asarray(sn.rtnodes, dtype=float) if getattr(sn, 'rtnodes', None) is not None else None
    for ind in range(sn.nnodes):
        nt = sn.nodetype[ind]
        if nt == NodeType.TRANSITION:
            tp = sn.nodeparam[ind]
            fph = np.atleast_1d(tp.firingphases)
            for m in range(int(tp.nmodes)):
                if _spn_is_immediate(tp.timingstrategies[m]):
                    continue
                fK = fph[m] if m < fph.size else np.nan
                if np.isnan(fK) or fK != 1.0 or m >= len(tp.firingproc) or tp.firingproc[m] is None:
                    return False
        elif nt == NodeType.SOURCE:
            ist = int(sn.nodeToStation[ind])
            for r in range(R):
                lam = sn.rates[ist, r]
                if np.isnan(lam) or lam <= 0:
                    continue
                v = np.atleast_2d(np.asarray(sn.procid, dtype=object))[ist, r]
                vid = int(v.value) if hasattr(v, 'value') else int(v)
                if vid != exp_id:
                    return False
                feeds = False
                if rtnodes is not None:
                    for jnd in range(sn.nnodes):
                        if sn.nodetype[jnd] == NodeType.PLACE and \
                                np.any(rtnodes[ind * R + r, jnd * R:(jnd + 1) * R] > 0):
                            feeds = True
                            break
                if not feeds:
                    return False
        elif nt == NodeType.PLACE and sn.isstateful[ind]:
            isf = int(sn.nodeToStateful[ind])
            st = getattr(sn, 'state', None)
            if st is not None and isf < len(st) and st[isf] is not None and np.asarray(st[isf]).size > 0:
                _, nir = toMarginalAggr(sn, ind, np.atleast_2d(np.asarray(st[isf], dtype=float)))
                if np.any(np.isinf(np.asarray(nir, dtype=float))):
                    return False
    return True


def ssa_fluid_refusal(sn, method: str = 'default'):
    """Whether SolverSSA can simulate this Fluid Stochastic Petri Net under ``method``.

    A FLUID NET RUNS ON THE NRM PETRI RUNNER ONLY. Its levels move continuously
    between firings, so the simulator is a piecewise-deterministic Markov
    process: the runner keeps one clock per timed mode over the marking, and the
    levels, their guard crossings and their bound hits ride beside those clocks
    as scheduled non-firing events (``_spn_fluid_run``). The serial engine walks
    the State arms of the queueing stations and has no level to move, so
    'serial' is refused by name and 'default'/'parallel' run the NRM. A net the
    NRM's reaction builder cannot read (a non-exponential firing) has no engine
    left, and is refused with the reason the builder would give. A
    marking-dependent firing or flow rate is read by the runner, segment by
    segment. Mirrors MATLAB ssa_fluid_refusal.m.

    Returns:
        (ok, reason): ok is True when the net holds no fluid, or holds fluid and method can run it
    """
    from ...sn.fluid_places import sn_has_fluid_places, sn_fluid_refusal
    if not sn_has_fluid_places(sn):
        return True, ''
    ok, reason = sn_fluid_refusal(sn)
    if not ok:
        return False, 'SolverSSA: ' + reason
    if method in ('serial', 'ssa'):
        return False, ("SolverSSA: the model is a fluid stochastic Petri net (Place.set_fluid), whose levels only "
                       "the NRM Petri runner moves. Use options.method='nrm' or 'default'.")
    allowed = (NodeType.PLACE, NodeType.TRANSITION, NodeType.SOURCE, NodeType.SINK)
    if any(sn.nodetype[i] not in allowed for i in range(sn.nnodes)):
        return False, ('SolverSSA: a fluid stochastic Petri net may hold only Place, Transition, Source and Sink '
                       'nodes; the NRM Petri runner has no hand-off between a level and a queueing station.')
    if not _spn_nrm_readable(sn):
        return False, ('SolverSSA: the fluid net has a non-exponential firing or Source arrival, or an infinite '
                       'marking, which the NRM Petri runner (the only engine that moves fluid levels) has no '
                       'form for.')
    return True, ''


def _firingdep_nrm_ok(sn) -> bool:
    """True when no transition mode carries a marking-dependent firing rate (a
    dispatch PREFERENCE for the serial engine, not a gate: see _firingdep_declared)."""
    return not _firingdep_declared(sn)


def _gd_nrm_ok(sn) -> bool:
    """True when no global (Whittle) dependence is declared. The NRM builds one
    propensity closure per reaction from the per-station population slice; a
    global handle reads the whole population matrix, which that closure does not
    receive. The serial engine carries the factor, so the model runs there."""
    return getattr(sn, 'gdscaling', None) is None


# =============================================================================
# Polling controller helpers
# =============================================================================
# A polling station has a single server that cycles through the class buffers it
# serves. The NRM carries the controller [mode, pos, swk, ctr] in the auxiliary
# per-node buffer of the polling node (bufs[ind]); mode 0 = PARKED, 1 = SERVING
# pos, 2 = SWITCHING towards pos, swk = 1-based phase of the switchover PH, ctr =
# visit budget. This mirrors the MATLAB solver_ssa_nrm controller exactly. Class
# indices are 0-based here (the buffer stores class ids as r+1 elsewhere, but the
# controller stores the 0-based pos, matching the polling_* helpers).

def _draw_from_dist(w):
    """Index drawn from the (unnormalized, nonnegative) weight vector w. Returns
    0 when the total weight is not positive."""
    w = np.asarray(w, dtype=float)
    tot = float(w.sum())
    if tot <= 0.0:
        return 0
    u = np.random.random() * tot
    c = 0.0
    for i in range(w.size):
        c += float(w[i])
        if u < c:
            return i
    return int(w.size) - 1


def _cache_access(sn, ind, read_class, contents):
    """Simulate one cache READ at cache node IND by a class-READ_CLASS job over the
    cache state CONTENTS (totalCacheCapacity content slots followed, when a
    retrieval system is present, by a per-item retrieval-occupancy bitmap and by
    block B, the per-retrieval-class count of requests merged onto an in-flight
    fetch). Returns (out_class, new_contents, category, released): out_class is
    the class the job leaves in -- out_class == -1 means the request merged onto
    a pending fetch and produces nothing yet -- category is 1 hit, 2
    miss/retrieval-complete, 3 delayed-hit, 4 begin-retrieval, and released is
    the list of (hit_class, count) freed by a completing fetch. A faithful
    sample-path port of State.afterEventCache (READ, is_simulation)."""
    from ...state.after_event_cache import _cpos, _get_ac
    npm = sn.nodeparam[ind]
    m = np.atleast_1d(_np_get(npm, 'itemcap', [0])).astype(int)
    h = int(len(m))
    ac = _np_get(npm, 'accost', None)
    repl = _np_get(npm, 'replacestrat', None)
    repl_name = repl.name if hasattr(repl, 'name') else str(repl)
    if repl_name == 'HLRU':
        repl_name = 'LRU'
    tcc = int(_np_get(npm, 'total_cache_capacity', 0) or 0)
    if tcc <= 0:
        tcc = int(np.sum(m))
    qadm = float(_np_get(npm, 'qlru', 1.0))
    pread = _np_get(npm, 'pread', None)
    p = np.atleast_1d(np.asarray(pread[read_class], dtype=float))
    hitcl = np.atleast_1d(_np_get(npm, 'hitclass', [])).astype(int)
    misscl = np.atleast_1d(_np_get(npm, 'missclass', [])).astype(int)
    _rci_raw = _np_get(npm, 'retrieval_class_indices', None)
    rci = np.array(list(_rci_raw), dtype=int) if _rci_raw is not None and len(_rci_raw) else np.array([], dtype=int)
    rci = rci[rci >= 0]
    retr_classes = _np_get(npm, 'retrieval_classes', None)
    rsc = _np_get(npm, 'retrieval_system_capacity', 0)
    has_retr = bool(np.any(np.atleast_1d(rsc).astype(float) > 0)) if rsc is not None else False
    is_from_retrieval = int(read_class) in set(int(x) for x in rci.tolist())
    nitems = int(_np_get(npm, 'nitems', 0) or 0)
    # block B (merged secondary requests) sits after the contents and the occupancy bitmap
    from ...state.ctmc_ssg import cache_retrieval_class_map
    rc_list, rc_items, rc_orig_class = cache_retrieval_class_map(sn, ind) if has_retr else ([], [], [])
    block_b_off = tcc + nitems
    released = []
    var = list(contents)        # read-only original
    varp = list(contents)       # working copy (returned)

    # default access-cost chain (accost=None): miss->list1 (reject 0), hit in list j promotes to j+1, hit in last list stays.
    if ac is None and h > 0:
        Rmat = np.zeros((h + 1, h + 1))
        for jj in range(h):
            Rmat[jj, jj + 1] = 1.0
        Rmat[h, h] = 1.0
        def _acv(row, col):
            return Rmat[row, col]
    else:
        def _acv(row, col):
            return _get_ac(ac, read_class, k, row, col)

    k = _draw_from_dist(p)      # 0-indexed item; the cached value is k+1
    miss_row = np.array([_acv(0, col) for col in range(h + 1)])
    l = _draw_from_dist(miss_row)   # 0 => reject, 1..h => list l-1
    posk = -1
    for col in range(min(tcc, len(var))):
        if var[col] == k + 1:
            posk = col
            break
    if is_from_retrieval:
        posk = -1   # a returning retrieval always COMPLETES its own miss

    total_upper = int(np.sum(m))
    if posk != -1:
        # ===================== CACHE HIT =====================
        out_class = int(hitcl[read_class])
        category = 1
        if posk < total_upper - int(m[h - 1]):
            # hit in list i < h: promote toward the last list
            repl_hit = 'LRU' if repl_name == 'QLRU' else repl_name
            mcum = np.cumsum(m)
            i_list = int(np.searchsorted(mcum, posk, side='right'))
            j_pos = posk - (int(np.sum(m[:i_list])) if i_list > 0 else 0)
            hit_row = np.array([_acv(1 + i_list, 1 + jj)
                                for jj in range(i_list, h)], dtype=float)
            inew = i_list + _draw_from_dist(hit_row)
            if repl_hit == 'FIFO':
                if inew != i_list:
                    varp[_cpos(m, i_list, j_pos)] = var[_cpos(m, inew, int(m[inew]) - 1)]
                    if m[inew] > 1:
                        hn = _cpos(m, inew, 0); tn = _cpos(m, inew, int(m[inew]) - 1)
                        varp[hn + 1:tn + 1] = var[hn:tn]
                    varp[_cpos(m, inew, 0)] = k + 1
            elif repl_hit == 'RR':
                if inew != i_list:  # staying in list i is a leaf hit: no change
                    r_pos = int(np.random.randint(int(m[inew])))
                    varp[_cpos(m, i_list, j_pos)] = var[_cpos(m, inew, r_pos)]
                    varp[_cpos(m, inew, r_pos)] = k + 1
            elif inew == i_list:
                # Staying in list i is a leaf hit (Gast-Van Houdt LRU(m)): LRU moves the item to the head, SFIFO changes nothing.
                if repl_hit != 'SFIFO' and j_pos > 0:
                    hi = _cpos(m, i_list, 0)
                    varp[hi + 1:hi + j_pos + 1] = var[hi:hi + j_pos]
                    varp[hi] = k + 1
            else:  # LRU, SFIFO
                if j_pos > 0:
                    hi = _cpos(m, i_list, 0)
                    varp[hi + 1:hi + j_pos + 1] = var[hi:hi + j_pos]
                varp[_cpos(m, i_list, 0)] = var[_cpos(m, inew, int(m[inew]) - 1)]
                if m[inew] > 1:
                    hn = _cpos(m, inew, 0); tn = _cpos(m, inew, int(m[inew]) - 1)
                    varp[hn + 1:tn + 1] = var[hn:tn]
                varp[_cpos(m, inew, 0)] = k + 1
        else:
            # hit in the last list h
            j_pos = posk - (int(np.sum(m[:h - 1])) if h > 1 else 0)
            if repl_name in ('LRU', 'HLRU', 'QLRU'):
                hh = _cpos(m, h - 1, 0)
                moved = var[hh + j_pos]
                if j_pos > 0:
                    varp[hh + 1:hh + j_pos + 1] = var[hh:hh + j_pos]
                varp[hh] = moved
        return out_class, varp, category, released

    # ===================== CACHE MISS / retrieval =====================
    if has_retr and not is_from_retrieval:
        rclass = -1
        if retr_classes is not None:
            rc_arr = np.atleast_2d(np.asarray(retr_classes))
            if k < rc_arr.shape[0] and read_class < rc_arr.shape[1]:
                rclass = int(rc_arr[k, read_class])
        if rclass != -1:
            in_retrieval = (tcc + k < len(var)) and var[tcc + k] != 0
            if in_retrieval:
                # DELAYED HIT: merges onto the in-flight fetch, held in block B
                # until it completes, then released in its own hit class.
                if rclass in rc_list:
                    bcol = block_b_off + rc_list.index(rclass)
                    if bcol < len(varp):
                        varp[bcol] += 1
                return -1, varp, 3, released
            # BEGIN retrieval: switch to the item's retrieval class, mark item.
            varp[tcc + k] = 1
            return rclass, varp, 4, released

    # COMPLETE the miss (retrieval return, or a plain miss): clear the bit and
    # admit item k+1 per the replacement policy.
    if is_from_retrieval and (tcc + k < len(varp)):
        varp[tcc + k] = 0
        # every request merged onto this fetch is released now as a delayed hit,
        # in the hit class of the job class that issued it
        for bslot in range(len(rc_list)):
            if rc_items[bslot] != k + 1:
                continue
            bcol = block_b_off + bslot
            if bcol < len(varp) and varp[bcol] > 0:
                hc = int(hitcl[rc_orig_class[bslot]])
                if hc >= 0:
                    released.append((hc, int(varp[bcol])))
                varp[bcol] = 0
    out_class = int(misscl[read_class])
    category = 2
    listidx = l - 1
    if listidx >= 0:
        head = _cpos(m, listidx, 0)
        tail = _cpos(m, listidx, int(m[listidx]) - 1)
        if repl_name in ('FIFO', 'LRU', 'SFIFO'):
            if m[listidx] > 1:
                varp[head + 1:tail + 1] = var[head:tail]
            varp[head] = k + 1
        elif repl_name == 'RR':
            r_pos = int(np.random.randint(int(m[listidx])))
            varp[_cpos(m, listidx, r_pos)] = k + 1
        elif repl_name == 'QLRU':
            if np.random.random() <= qadm:
                if m[listidx] > 1:
                    varp[head + 1:tail + 1] = var[head:tail]
                varp[head] = k + 1
    return out_class, varp, category, released


def _poll_serve_gate(ctrl, r):
    """1 when the polling controller ctrl is SERVING class r, else 0. This is the
    single-server gate that turns a class-r service departure on only while the
    server attends class r."""
    if ctrl is not None and len(ctrl) >= 2 and int(ctrl[0]) == 1 and int(ctrl[1]) == r:
        return 1.0
    return 0.0


def _poll_sw_rate(ctrl, pinfo):
    """Total leaving rate of the switchover phase the controller currently
    occupies, i.e. -D0(swk,swk) of the switchover PH into buffer pos; 0 unless the
    server is SWITCHING. The competition between advancing to another phase and
    absorbing is resolved at firing time by the run loop."""
    if ctrl is None or len(ctrl) < 3 or int(ctrl[0]) != 2:
        return 0.0
    pos = int(ctrl[1])
    swk = int(ctrl[2])
    D0 = pinfo['sw_d0'][pos]
    if D0 is None:
        return 0.0
    return float(-D0[swk - 1, swk - 1])


def _poll_land_ctrl(pinfo, q, mode, budget):
    """Controller row [mode, pos, swk, ctr] the server lands in after polling_next
    resolves (q, mode, budget): SERVING q with the visit budget, SWITCHING into q
    with the entry phase drawn from the switchover PH (1-based), or PARKED at the
    canonical q. Mirrors State.pollingLand specialized to the single-server
    polling station the NRM carries (exponential service, no in-service phase)."""
    if mode == 1:
        return [1, int(q), 0, int(budget)]
    if mode == 2:
        swk = _draw_from_dist(pinfo['sw_pie'][q]) + 1
        return [2, int(q), int(swk), 0]
    return [0, int(q), 0, 0]  # parked


def _sched_of(sn, ist: int):
    """Scheduling strategy at station index ist."""
    return sn.sched[ist]


def _is_buffered(ind: int, sn) -> bool:
    """True for stations whose waiting jobs are held in an ordered buffer."""
    if not sn.isstation[ind]:
        return False
    ist = int(sn.nodeToStation[ind])
    return _sched_of(sn, ist) in _BUFFERED_SCHED


def _is_list_sched(ind: int, sn) -> bool:
    """
    True for stations whose buffer holds the FULL ordered job list rather than
    only the waiting jobs.
    """
    if not sn.isstation[ind]:
        return False
    return _sched_of(sn, int(sn.nodeToStation[ind])) in _LIST_SCHED


def _is_preemptive(ind: int, sn) -> bool:
    """
    True for the preempt-resume policies, whose arrivals displace an incumbent
    instead of queueing behind it.
    """
    if not sn.isstation[ind]:
        return False
    return _sched_of(sn, int(sn.nodeToStation[ind])) in _PREEMPTIVE_SCHED


def _is_retrial_station(ind: int, sn) -> bool:
    """
    True for stations with a retrial orbit: their freed servers are not filled
    by promotion, only by a successful RETRY.

    sn.retrialType == 0 is ambiguous (it is also the "no retrial" default), so
    the test reads retrialProc, whose entry is None exactly when no retrial is
    configured.
    """
    if not sn.isstation[ind]:
        return False
    proc = getattr(sn, 'retrialProc', None)
    if proc is None:
        return False
    ist = int(sn.nodeToStation[ind])
    if ist < 0 or ist >= len(proc):
        return False
    return any(p is not None for p in proc[ist])


def _pick_preempted(nvec, buf, jnd: int, arr_class: int, R: int, smap: _Smap) -> int:
    """
    Class (1-based) of the incumbent displaced by an arrival of class arr_class
    (0-based) at node jnd, drawn in proportion to the servers' class
    occupancies, as State.afterEventStation weights its preemption branches by
    si_preempt/sum(space_srv). Returns 0 when no server holds a job.

    nvec already counts the arrival, so it is discounted here to recover the
    pre-arrival in-service composition (in-service = population minus buffer
    occupancy).
    """
    insvc = _class_counts(nvec, smap, jnd)
    for r in range(R):
        insvc[r] -= sum(1 for cl in buf if cl == r + 1)
        if r == arr_class:
            insvc[r] -= 1.0        # discount the job that just arrived
    insvc[insvc < 0] = 0.0
    tot = float(np.sum(insvc))
    if tot <= 0:
        return 0
    u = np.random.random() * tot
    acc = 0.0
    last = 0
    for r in range(R):
        if insvc[r] > 0:
            last = r + 1
            acc += insvc[r]
            if u < acc:
                return r + 1
    return last


def _pick_from_buffer(buf, sn, ist: int) -> int:
    """
    Index of the waiting job that the discipline at station ist promotes into
    service. The buffer is ordered newest-first / oldest-last, matching the
    convention of State.afterEventStation's space_buf.
    """
    sched = _sched_of(sn, ist)
    n = len(buf)
    if sched == SchedStrategy.FCFS:
        return n - 1                       # oldest
    if sched in (SchedStrategy.LCFS, SchedStrategy.LCFSPR):
        return 0                           # newest / most recently preempted
    if sched == SchedStrategy.SIRO:
        # uniform draw over waiting jobs reproduces State.afterEventStation's (nir-sir)/(ni-sum(sir)) promotion probability exactly.
        return int(np.floor(np.random.random() * n))
    arr = list(buf)
    if sched == SchedStrategy.HOL:
        # Highest priority (lowest classprio value); FCFS within the group, so
        # the oldest = the last matching position.
        best = min(_class_prio(sn, c - 1) for c in arr)
        for i in range(n - 1, -1, -1):
            if _class_prio(sn, arr[i] - 1) == best:
                return i
    if sched in (SchedStrategy.SEPT, SchedStrategy.LEPT):
        # Shortest (SEPT) or longest (LEPT) expected processing time, i.e. the
        # highest or lowest service rate. Oldest first within a class.
        rates_row = np.asarray(sn.rates[ist], dtype=float).reshape(-1)
        vals = [rates_row[c - 1] for c in arr]
        finite = [v for v in vals if np.isfinite(v)]
        if not finite:
            return n - 1
        best = max(finite) if sched == SchedStrategy.SEPT else min(finite)
        for i in range(n - 1, -1, -1):
            if np.isfinite(vals[i]) and vals[i] == best:
                return i
    raise LineUnsupportedValueError(f"_pick_from_buffer: unsupported buffered policy {sched}", error_id='LINE:unsupported:Scheduling')


def _has_service(sn, ist: int, k: int) -> bool:
    """Whether class k has an enabled service process at station ist."""
    return not np.isnan(sn.rates[ist, k])


def _class_prio(sn, r: int) -> int:
    if sn.classprio is None:
        return 0
    cp = np.asarray(sn.classprio).flatten()
    return int(cp[r]) if r < len(cp) else 0


# =============================================================================
# PS-family sharing factors
#
# Each returns the multiplier applied to the class-r service rate, i.e. the
# fraction of total service capacity class r receives in population state
# NPOP. All mirror the corresponding case of State.afterEventStation
# specialized to exponential (single-phase) service, where the phase
# population kir equals the class population nir.
# =============================================================================
_WEIGHTED_SCHED = (SchedStrategy.DPS, SchedStrategy.GPS,
                   SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO)


def _sched_weights(sn, ist: int, R: int) -> np.ndarray:
    """Normalized per-class DPS/GPS weights of station ist, from sn.schedparam."""
    w = np.asarray(sn.schedparam, dtype=float)[ist, :R].copy()
    tot = float(np.sum(w))
    if tot <= 0:
        raise ValueError(
            f"Station {ist} has weighted (DPS/GPS) scheduling with non-positive total weight.")
    return w / tot


def _build_sched_weights(sn, R: int):
    """
    Normalized weights per station, None for policies that do not read them.
    State.afterEventStation rejects multi-server DPS/GPS, so fail on those
    rather than silently simulating a different station.
    """
    wnorm = [None] * sn.nstations
    for ist in range(sn.nstations):
        s = _sched_of(sn, ist)
        if s in _WEIGHTED_SCHED:
            wnorm[ist] = _sched_weights(sn, ist, R)
            if sn.nservers[ist] > 1:
                raise LineUnsupportedValueError(f"Multi-server {s} stations are not supported yet.", error_id='LINE:unsupported:MultiServer')
    return wnorm


def _dpsshare(w, npop, r: int) -> float:
    """DPS: class r receives w_r*n_r/(w.n) of the single server."""
    den = float(np.dot(w, npop))
    if den <= 0:
        return 0.0
    return float(w[r] * npop[r] / den)


def _gpsshare(w, npop, r: int) -> float:
    """GPS: w_r/(w.c) with c_s = 1{n_s>0}: weights split across active classes."""
    if npop[r] <= 0:
        return 0.0
    den = float(np.dot(w, (np.asarray(npop) > 0).astype(float)))
    if den <= 0:
        return 0.0
    return float(w[r] / den)


def _is_urgent(sn, npop, r: int) -> bool:
    """True when class r is in the most urgent non-empty priority group.
    LINE orders priorities with lower value = more urgent."""
    occupied = [s for s in range(len(npop)) if npop[s] > 0]
    if not occupied:
        return False
    return _class_prio(sn, r) == min(_class_prio(sn, s) for s in occupied)


def _prio_group(sn, npop, r: int) -> np.ndarray:
    """Population vector restricted to the priority group of class r."""
    act = np.zeros(len(npop), dtype=float)
    pr = _class_prio(sn, r)
    for s in range(len(npop)):
        if _class_prio(sn, s) == pr:
            act[s] = npop[s]
    return act


def _prio_pop(sn, npop, r: int, c: float) -> float:
    """Population the lld factor is evaluated at: the full station population
    below capacity, the priority-group population above it."""
    ni = float(np.sum(npop))
    if ni <= c or not _is_urgent(sn, npop, r):
        return ni
    return float(np.sum(_prio_group(sn, npop, r)))


def _prio_vec(sn, npop, r: int, c: float) -> np.ndarray:
    """Population vector the cd factor is evaluated at for DPSPRIO/GPSPRIO.
    PSPRIO instead uses the full vector in both branches; that asymmetry is
    inherited from State.afterEventStation and reproduced here."""
    ni = float(np.sum(npop))
    if ni <= c or not _is_urgent(sn, npop, r):
        return np.asarray(npop, dtype=float)
    return _prio_group(sn, npop, r)


def _psprioshare(sn, npop, r: int, c: float) -> float:
    """PSPRIO: PS below capacity; above it only the most urgent non-empty group
    shares the servers and every other class is frozen."""
    ni = float(np.sum(npop))
    if ni <= 0:
        return 0.0
    if ni <= c:
        return float((npop[r] / ni) * min(ni, c))
    if not _is_urgent(sn, npop, r):
        return 0.0
    niprio = float(np.sum(_prio_group(sn, npop, r)))
    return float((npop[r] / niprio) * min(niprio, c))


def _dpsprioshare(sn, w, npop, r: int, c: float) -> float:
    """DPSPRIO: DPS below capacity, DPS restricted to the urgent group above."""
    ni = float(np.sum(npop))
    if ni <= 0:
        return 0.0
    if ni <= c:
        return _dpsshare(w, npop, r)
    if not _is_urgent(sn, npop, r):
        return 0.0
    return _dpsshare(w, _prio_group(sn, npop, r), r)


def _gpsprioshare(sn, w, npop, r: int, c: float) -> float:
    """GPSPRIO: GPS below capacity, GPS restricted to the urgent group above."""
    ni = float(np.sum(npop))
    if ni <= 0:
        return 0.0
    if ni <= c:
        return _gpsshare(w, npop, r)
    if not _is_urgent(sn, npop, r):
        return 0.0
    return _gpsshare(w, _prio_group(sn, npop, r), r)


def _is_ps_family(sched) -> bool:
    """The processor-sharing family, whose utilization is the share of service
    capacity a class receives rather than a server-occupancy count."""
    return sched in (SchedStrategy.PS, SchedStrategy.LPS, SchedStrategy.DPS,
                     SchedStrategy.GPS, SchedStrategy.PSPRIO,
                     SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO)


def _ps_family_util(sn, w, npop, k: int, servers: float, sched) -> float:
    """Class-k utilization of a PS-family station: the share of service capacity
    class k receives, divided by the server count. The lld/cd scalings are
    excluded on purpose, as they rescale work rather than server occupancy."""
    if sched in (SchedStrategy.PS, SchedStrategy.LPS):
        total = float(np.sum(npop))
        if total <= 0:
            return 0.0
        return float((npop[k] / total) * min(servers, total) / servers)
    if sched == SchedStrategy.DPS:
        return _dpsshare(w, npop, k) / servers
    if sched == SchedStrategy.GPS:
        return _gpsshare(w, npop, k) / servers
    if sched == SchedStrategy.PSPRIO:
        return _psprioshare(sn, npop, k, servers) / servers
    if sched == SchedStrategy.DPSPRIO:
        return _dpsprioshare(sn, w, npop, k, servers) / servers
    if sched == SchedStrategy.GPSPRIO:
        return _gpsprioshare(sn, w, npop, k, servers) / servers
    return 0.0


# =============================================================================
# G-network signals
#
# A signal class never joins the station it reaches: it acts on the jobs already
# there and is annihilated (api.state.signal_removal / MATLAB
# State.afterEventStationSignal). That makes it an arrival-side effect exactly
# like balking, so the departure rate is unchanged and only the arrival outcome
# differs. The reference enumerates every victim subset with its probability
# because it builds a generator; a simulator instead draws the batch size and
# the victims, which is equivalent and avoids the enumeration.
# =============================================================================
class _Sig:
    __slots__ = ('on', 'sn', 'issignal', 'nonsignal')

    def __init__(self, sn):
        self.on = False
        iss = getattr(sn, 'issignal', None)
        if iss is None or np.size(iss) == 0 or not np.any(np.asarray(iss)):
            return
        # A REPLY class is a signal that is NOT annihilated: it carries the call
        # result onward and releases the caller's held server (_Rep), so it is
        # routed as an ordinary job here.
        from ...state.reply_block import is_reply_class
        issig = np.asarray(iss).ravel().astype(bool).copy()
        for r in range(issig.size):
            if issig[r] and is_reply_class(sn, r):
                issig[r] = False
        if not np.any(issig):
            return
        self.on = True
        self.sn = sn
        self.issignal = issig
        self.nonsignal = [r for r in range(len(self.issignal)) if not self.issignal[r]]


def _sig_is_signal_arrival(sig, dest_pos, R, smap: _Smap) -> bool:
    """True when the state slot dest_pos is a signal class at a station."""
    s = int(smap.cls[dest_pos])
    jnd = int(smap.node[dest_pos])
    return bool(sig.issignal[s]) and bool(sig.sn.isstation[jnd])


def _sig_remove_job(nvec, smap: _Smap, jnd: int, r: int) -> None:
    """
    Remove one class-r job from node jnd, drawing which phase it was in from
    the per-phase populations. Jobs of a class in the same phase are
    exchangeable, so the draw is proportional to the phase occupancies; for a
    single-phase class this is the plain decrement of the class's only slot.
    """
    sl = smap.class_slots(jnd, r)
    counts = np.asarray(nvec[sl], dtype=float)
    tot = float(np.sum(counts))
    if tot <= 0:
        return
    u = np.random.random() * tot
    acc = 0.0
    for kk in range(counts.size):
        acc += counts[kk]
        if counts[kk] > 0 and u < acc:
            nvec[sl.start + kk] -= 1.0
            return
    nvec[sl.start + int(np.flatnonzero(counts > 0)[-1])] -= 1.0


def _sig_apply(sig, nvec, buffers, dest_pos, R, mi, smap: _Smap):
    """Apply the arrival of a signal class at a station: pick victims, remove."""
    from ...state.signal_removal import is_catastrophe_signal, signal_batch_pmf
    from ....constants import RemovalPolicy
    sn = sig.sn
    jnd = int(smap.node[dest_pos])
    cls = int(smap.cls[dest_pos])
    ist = int(sn.nodeToStation[jnd])

    # CATASTROPHE empties the station of every job, ignoring the batch-size
    # distribution: a catastrophe removes all jobs by definition.
    if is_catastrophe_signal(sn, cls):
        nvec[smap.node_slots(jnd)] = 0.0
        buffers[jnd].clear()
        return

    # eligible victims: forJobClass restricts to that class, else every non-signal class (Gelenbe negative customer); sn.signaltarget 0-based (-1=none).
    tgt = -1
    st = getattr(sn, 'signaltarget', None)
    if st is not None and cls < len(st):
        tgt = int(st[cls])
    tgtclasses = [tgt] if tgt >= 0 else list(sig.nonsignal)
    tgtclasses = [r for r in tgtclasses if _class_pop(nvec, smap, jnd, r) > 0]
    ntot = float(sum(_class_pop(nvec, smap, jnd, r) for r in tgtclasses))
    if not tgtclasses or ntot <= 0:
        return   # no victim: the signal simply vanishes

    # batch size drawn from the reference pmf, clipped at the eligible population.
    kvals, kprobs = signal_batch_pmf(sn, cls, int(ntot))
    u = np.random.random()
    acc = 0.0
    k = int(kvals[-1])
    for kv, kp in zip(kvals, kprobs):
        acc += kp
        if acc >= u:
            k = int(kv)
            break

    policy = RemovalPolicy.RANDOM
    pol = getattr(sn, 'signalrempolicy', None)
    if pol is not None and cls < len(pol) and pol[cls] is not None:
        policy = pol[cls]

    for _step in range(k):
        if not _sig_remove_one(sn, nvec, buffers, jnd, ist, tgtclasses,
                               policy, R, mi, smap):
            break   # already drained


def _sig_remove_one(sn, nvec, buffers, jnd, ist, tgtclasses, policy, R, mi,
                    smap: _Smap) -> bool:
    """Remove one victim under the signal's removal policy."""
    from ....constants import RemovalPolicy
    buf = buffers[jnd]
    wait_idx = [i for i in range(len(buf)) if (buf[i] - 1) in tgtclasses]
    nwait = len(wait_idx)
    nsrv = 0.0
    for r in tgtclasses:
        nsrv += max(0.0, _class_pop(nvec, smap, jnd, r)
                    - sum(1 for cl in buf if cl == r + 1))
    if nwait == 0 and nsrv <= 0:
        return False

    # FCFS/LCFS rank the ordered (newest-first) buffer by age; count-only buffers (SIRO/SEPT/LEPT) have no age and degenerate to a uniform draw.
    is_ordered = _sched_of(sn, ist) in (SchedStrategy.FCFS, SchedStrategy.HOL,
                                        SchedStrategy.LCFS)
    age_ordered = is_ordered and policy in (RemovalPolicy.FCFS, RemovalPolicy.LCFS)
    if age_ordered and nwait > 0:
        pick = wait_idx[-1] if policy == RemovalPolicy.FCFS else wait_idx[0]
        victim = buf[pick] - 1
        del buffers[jnd][pick]
        _sig_remove_job(nvec, smap, jnd, victim)
        return True

    # RANDOM draws uniformly over waiting and in-service alike; FCFS/LCFS drain
    # the waiting line before reaching into the servers.
    if policy == RemovalPolicy.RANDOM:
        total = nwait + nsrv
    else:
        total = nwait if nwait > 0 else nsrv
    if nwait > 0 and (policy != RemovalPolicy.RANDOM
                      or np.random.random() * total < nwait):
        pick = wait_idx[int(np.random.random() * nwait)]
        victim = buf[pick] - 1
        del buffers[jnd][pick]
        _sig_remove_job(nvec, smap, jnd, victim)
        return True

    # an in-service victim, uniform over the eligible in-service jobs
    target = np.random.random() * nsrv
    acc = 0.0
    for r in tgtclasses:
        cnt = max(0.0, _class_pop(nvec, smap, jnd, r)
                  - sum(1 for cl in buf if cl == r + 1))
        acc += cnt
        if cnt > 0 and target < acc:
            _sig_remove_job(nvec, smap, jnd, r)
            # freed server pulls the head of line, i.e. the leaving buffer job (in-service = population minus buffer occupancy).
            total_new = float(np.sum(nvec[smap.node_slots(jnd)]))
            if len(buffers[jnd]) > max(0.0, total_new - mi[jnd]):
                buffers[jnd].pop()   # head of line: the oldest waiting job
            return True
    return False


# =============================================================================
# Balking and reneging
# =============================================================================
class _Balk:
    """
    Per (station,class) balking threshold table, for the QUEUE_LENGTH strategy.

    A balked job is lost: it has left its source but never joins the
    destination, so the departure RATE is unchanged and only the arrival
    outcome differs (State.afterEventStation scales the admitted branches by
    1-balkProb and adds a balked branch of probability balkProb that leaves the
    destination state untouched). Only QUEUE_LENGTH is a pure function of the
    state vector; EXPECTED_WAIT / COMBINED depend on the mean wait and are
    rejected by the analyzers.
    """

    __slots__ = ('on', 'strategy', 'thresholds', 'isstation', 'nodeToStation')

    def __init__(self, sn):
        self.on = False
        bs = getattr(sn, 'balkingStrategy', None)
        if bs is None or np.size(bs) == 0:
            return
        from ....lang.base import BalkingStrategy
        if not np.any(np.asarray(bs) == int(BalkingStrategy.QUEUE_LENGTH)):
            return
        self.on = True
        self.strategy = np.asarray(bs)
        self.thresholds = sn.balkingThresholds
        self.isstation = sn.isstation
        self.nodeToStation = sn.nodeToStation


def _balk_draw(balk, nvec, dest_pos, R, smap: _Smap) -> bool:
    """
    True if the job routed to state slot dest_pos balks. The threshold table is
    scanned in order and the FIRST interval containing the pre-arrival total
    station population wins, matching State.afterEventStation.
    """
    from ....lang.base import BalkingStrategy
    jnd = int(smap.node[dest_pos])
    s = int(smap.cls[dest_pos])
    if not balk.isstation[jnd]:
        return False
    ist = int(balk.nodeToStation[jnd])
    if ist < 0 or balk.strategy[ist, s] != int(BalkingStrategy.QUEUE_LENGTH):
        return False
    qlen = float(np.sum(nvec[smap.node_slots(jnd)]))   # pre-arrival population
    th = balk.thresholds[ist][s] if balk.thresholds is not None else None
    if not th:
        return False
    balk_prob = 0.0
    for t in th:
        if qlen >= t[0] and qlen <= t[1]:
            balk_prob = float(t[2])
            break
    return balk_prob > 0.0 and np.random.random() < balk_prob


def _is_physical_capacity(sn, ist: int, job_class: int) -> bool:
    """True when station ist declares a PHYSICAL drop rule (anything other than
    WaitingQueue) for job_class. Mirrors State.isPhysicalCapacity: only a
    physical-drop station loses a refused arrival; a WaitingQueue region parks
    it instead (handled by the FCR gate, not here)."""
    droprule = getattr(sn, 'droprule', None)
    if droprule is None:
        return False
    dr = np.asarray(droprule)
    if ist >= dr.shape[0] or (dr.ndim > 1 and job_class >= dr.shape[1]):
        return False
    from ...sn.network_struct import DropStrategy as _Drop
    val = int(dr[ist, job_class]) if dr.ndim > 1 else int(dr[ist])
    return val != int(_Drop.WAITQ)


def _capacity_loss(sn, nvec, dest_pos, R, smap: _Smap) -> bool:
    """True if an OPEN-class job routed to state slot dest_pos is lost because
    its destination is a physically finite-capacity station already at cap.
    Mirrors State.afterEventStation's hasRoom + arrivalIsLost gate, which the
    NRM reaction network otherwise omits -- letting a capped queue (e.g. an
    open PAS/OI M/M/K/N station) overflow far past sn.cap under simulation.

    A refused CLOSED job must BLOCK, not vanish from the conserved population,
    so _arrival_is_lost returns False for it and this gate does not drop it.
    Mirrors MATLAB/Java capacityLoss in solver_ssa_nrm."""
    from ...state.after_event_station import _arrival_is_lost
    jnd = int(smap.node[dest_pos])
    dst_c = int(smap.cls[dest_pos])
    nodeToStation = np.asarray(sn.nodeToStation).flatten()
    if jnd >= nodeToStation.size:
        return False
    ist = int(nodeToStation[jnd])
    if ist < 0:
        return False
    if not _is_physical_capacity(sn, ist, dst_c) or not _arrival_is_lost(sn, ist, dst_c):
        return False
    cap = np.asarray(sn.cap).flatten() if getattr(sn, 'cap', None) is not None else None
    total = sum(_class_pop(nvec, smap, jnd, r) for r in range(R))   # pre-arrival
    if cap is not None and ist < cap.size and np.isfinite(cap[ist]) and total >= cap[ist]:
        return True
    classcap = getattr(sn, 'classcap', None)
    if classcap is not None:
        cc = np.asarray(classcap)
        if ist < cc.shape[0] and dst_c < cc.shape[1]:
            lim = cc[ist, dst_c]
            if lim > 0 and _class_pop(nvec, smap, jnd, dst_c) >= lim:
                return True
    return False


# A firing has THREE outcomes, not two. _fire_reaction returns the destination
# state row when the job moves, -1 when it moves nowhere (self-loop, or lost:
# the source departs and the job is discarded), and _BLOCKED when the departure
# does not happen at all -- the source keeps the job and no slot changes.
_BLOCKED = -2


class _Block:
    """Destination-side BLOCKING: a refused arrival that may NOT be dropped.

    ``_capacity_loss`` above answers the OPEN half of the same question, and
    returns False for a closed class precisely because a closed network's
    population is an invariant. Nothing then stopped the reaction, so the NRM
    fired into the full station anyway and reported the UNCONSTRAINED answer
    (BUG-81): on a closed 3-queue tandem, N=6, Q2 capped at 2, it gave QLen
    [1.96 2.07 1.97] against the exact [3.609 0.971 1.420] -- a mean of 2.07 at
    a station that holds 2 -- while the serial engine, whose producer already
    implements the contract, gave the exact answer.

    Blocking is the THIRD outcome of a firing. The departure does not occur, the
    source is not decremented, no buffer moves; only the reaction's own clock is
    redrawn, which is exact by memorylessness (the residual of an exponential,
    or of the current PH phase, is that same exponential). It is what SolverCTMC
    does when ``matchrow`` cannot find the over-capacity target and drops the
    arc, which is why the two now agree.

    The gate is deliberately NARROWER than State.afterEventStation's: it fires
    for a CLOSED class, and for an OPEN class only at a destination whose drop
    rule blocks (BAS, BBS, RSRD, or sn.isbasdestination), so every open-class drop
    path -- M/M/1/K included -- keeps the sample path it had. A station whose cap cannot bind (the usual
    cap = N default) never enters ``can``, so ``on`` stays False and the whole
    mechanism costs nothing on models that do not need it.
    """

    __slots__ = ('on', 'can', 'cap', 'ccap', 'node2st', 'last_dest')

    def __init__(self, sn, R: int):
        self.on = False
        # the destination slot of the last refused firing, read by the true-BAS
        # become-blocked move (_Bas) to find the held job's target
        self.last_dest = -1
        M = int(sn.nstations)
        self.node2st = np.asarray(sn.nodeToStation).flatten().astype(int)
        cap = np.asarray(sn.cap, dtype=float).flatten() if getattr(sn, 'cap', None) is not None \
            else np.full(M, np.inf)
        if cap.size < M:
            cap = np.concatenate([cap, np.full(M - cap.size, np.inf)])
        ccap = np.asarray(getattr(sn, 'classcap', None), dtype=float) \
            if getattr(sn, 'classcap', None) is not None else np.full((M, R), np.inf)
        ccap = np.atleast_2d(ccap)
        # a non-positive class cap is "unset", not "holds nothing"
        ccap = np.where(ccap > 0, ccap, np.inf)
        njobs = np.asarray(sn.njobs, dtype=float).flatten()
        # A cap that CANNOT BIND is not a blocking site. Every closed model
        # carries cap[ist] = N by default, and a station that can hold the whole
        # population never refuses one: the arriving job is itself one of the N,
        # so the pre-arrival count is at most N-1. Excluding those is what keeps
        # `on` False -- and the per-firing test unpaid -- on ordinary models.
        # An open class present anywhere makes a finite station cap binding
        # again, since its jobs are not counted in N.
        closed_total = float(np.sum(njobs[np.isfinite(njobs)]))
        any_open = bool(np.any(np.isinf(njobs)))
        can = np.zeros((M, R), dtype=bool)
        from ...state.after_event_station import _arrival_is_lost
        for ist in range(M):
            for r in range(R):
                if r >= njobs.size:
                    continue
                if np.isinf(njobs[r]):
                    # An OPEN class LOSES a refused arrival (_capacity_loss), unless
                    # the destination declares a blocking rule (BAS, BBS, RSRD, or
                    # the upstream BAS form, sn.isbasdestination): then the arrival
                    # is not enabled and the upstream departure waits, as
                    # State.after_event_station removes the row. Without this the
                    # NRM fired into the full station (an open BBS tandem with a
                    # capacity-1 second queue held 0.97 there and 0.50 upstream,
                    # against the exact 0.49 and 2.55).
                    lim_st = cap[ist] if ist < cap.size else np.inf
                    lim_cl = ccap[ist, r] if (ist < ccap.shape[0] and r < ccap.shape[1]) else np.inf
                    if (np.isfinite(lim_st) or np.isfinite(lim_cl)) and not _arrival_is_lost(sn, ist, r):
                        can[ist, r] = True
                    continue
                lim_st = cap[ist] if ist < cap.size else np.inf
                lim_cl = ccap[ist, r] if (ist < ccap.shape[0] and r < ccap.shape[1]) else np.inf
                binds_st = np.isfinite(lim_st) and (any_open or lim_st < closed_total)
                binds_cl = np.isfinite(lim_cl) and lim_cl < njobs[r]
                if binds_st or binds_cl:
                    can[ist, r] = True
        self.can = can
        self.cap = cap
        self.ccap = ccap
        self.on = bool(can.any())

    def is_blocked(self, nvec, dest_pos: int, src_row: int, R: int, smap: _Smap) -> bool:
        """True when a class-r job routed to state slot ``dest_pos`` cannot be
        admitted and the firing must be cancelled.

        The population read is the PRE-arrival one, minus the departing job when
        it currently sits at the destination node: a self-loop or a feedback arc
        at a station already at cap would otherwise block itself forever, while
        the reference producer sees the state AFTER the departure half. The FCR
        gate discounts its source in the same region for the same reason.
        """
        if not self.on:
            return False
        jnd = int(smap.node[dest_pos])
        if jnd >= self.node2st.size:
            return False
        ist = int(self.node2st[jnd])
        r = int(smap.cls[dest_pos])
        if ist < 0 or ist >= self.can.shape[0] or r >= self.can.shape[1] or not self.can[ist, r]:
            return False
        same_node = 0 <= src_row < smap.node.size and int(smap.node[src_row]) == jnd
        if np.isfinite(self.cap[ist]):
            total = sum(_class_pop(nvec, smap, jnd, k) for k in range(R))
            if same_node:
                total -= 1.0
            if total >= self.cap[ist]:
                return True
        lim = self.ccap[ist, r]
        if np.isfinite(lim):
            pop = _class_pop(nvec, smap, jnd, r)
            if same_node and int(smap.cls[src_row]) == r:
                pop -= 1.0
            if pop >= lim:
                return True
        return False


class _Bas:
    """True-BAS held jobs of the NRM (BUG-110), the reaction-network twin of the
    trailing held-job block the serial engine and SolverCTMC carry.

    STATE. One counter per (blocking station, target code), ``held[ind][k]`` for
    the code ``codes[ind][k] = bas_code(r, jst, s)`` of ``ctmc_ssg.bas_marker_codes``:
    the number of completed class-r jobs station ``ind`` holds for station jst,
    where they will enter as class s. A held job STAYS in the population of its
    station (nvec, and svcph at a buffered-PH node, in the phase it completed
    from) and keeps its server; it is not in the waiting buffer.

    REACTIONS. (1) A departure of class r at a blocking station fires at its
    ordinary propensity times the FREE SHARE (nr - h_r)/nr, nr the class-r jobs in
    service there (held ones included) and h_r the class-r jobs held; a single
    server holding any job does not complete at all (ssa_bas_enabled.m, "fresh"
    arc). (2) When the routing draw of such a departure meets a destination that
    refuses it (_Block) and the target code is one of the station's, the firing
    is the BECOME-BLOCKED move: one more job held for that code, nothing else
    changes, and it is not a departure (it is netted out of TN like a blocked
    firing). A refusal for a target that is not a code of the station stays a
    disabled departure, as State.basBlockArc returns nothing there. (3) A held
    job TRANSFERS as soon as its target admits it, in zero time: the serial
    engine's transfer arc runs at the immediate rate 1e7 with routing
    probability 1, and the transfer IS a departure of the blocking station (a
    START for the job it promotes there) and an arrival at the target. When
    several held jobs could enter, one (station, code) pair is picked uniformly,
    as equal 1e7 rates do, and the cascade repeats until none can.

    MEASURES (ssa_bas_held.m, serial _add_bas_held). QLen in the DESTINATION
    convention (BUG-82): the held-job time integral is taken off (ind, r) and
    added to (jst, s). Util at an INF blocking station drops the held jobs; at
    any other blocking station Util is the rate form T/mu/c of the serial
    analyzer, which the held (and blocked) time does not enter. RespT is read
    from the shifted QLen, TN counts the transfers and not the become-blocked
    moves.
    """

    __slots__ = ('on', 'nodes', 'codes', 'held', 'code_of', 'dec', 'single', 'is_inf', 'ist')

    def __init__(self, sn, R: int):
        self.on = False
        self.nodes = []
        self.codes = {}
        self.held = {}
        self.code_of = {}
        self.dec = {}
        self.single = {}
        self.is_inf = {}
        self.ist = {}
        isb = getattr(sn, 'isbasblocking', None)
        if isb is None or not np.any(np.asarray(isb).ravel() == 1):
            return
        from ...state.ctmc_ssg import _is_bas_station, bas_marker_codes, bas_decode, _bas_single_server
        for ind in range(int(sn.nnodes)):
            if not bool(sn.isstation[ind]):
                continue
            ist = int(sn.nodeToStation[ind])
            if not _is_bas_station(sn, ist):
                continue
            codes = bas_marker_codes(sn, ind)
            if not codes:
                continue
            self.nodes.append(ind)
            self.codes[ind] = list(codes)
            self.held[ind] = np.zeros(len(codes))
            self.dec[ind] = [bas_decode(sn, c) for c in codes]
            self.code_of[ind] = {self.dec[ind][k]: k for k in range(len(codes))}
            self.single[ind] = _bas_single_server(sn, ist)
            self.is_inf[ind] = _sched_of(sn, ist) in (SchedStrategy.INF, SchedStrategy.EXT)
            self.ist[ind] = ist
        self.on = len(self.nodes) > 0

    def held_class(self, ind: int, r: int) -> float:
        """Class-r jobs held at node ind, over all of their targets."""
        h = self.held[ind]
        return float(sum(h[k] for k, (rr, _j, _s) in enumerate(self.dec[ind]) if rr == r))

    def any_held(self) -> bool:
        return any(np.any(self.held[ind] > 0) for ind in self.nodes)

    def free_share(self, ind: int, r: int, X, bufs, smap: _Smap) -> float:
        """(nr - h_r)/nr of class r at the blocking node ind, 0 for a blocked single server."""
        h = self.held[ind]
        if not np.any(h > 0):
            return 1.0
        if self.single[ind]:
            return 0.0
        waiting = sum(1 for cl in bufs[ind] if cl == r + 1) if bufs is not None else 0
        nr = _class_pop(X, smap, ind, r) - waiting
        hr = self.held_class(ind, r)
        if nr <= 0 or nr - hr <= 0:
            return 0.0
        return (nr - hr) / nr


class _Rep:
    """Servers held for a pending REPLY (synchronous call) in the NRM, the twin of the
    reply block the serial engine carries (api/state/reply_block, MATLAB ssa_reply_held.m).

    STATE. ``held[ind][r]``, one counter per (caller node ind, calling class r) with
    ``sn.replyblock[ind, r] > 0``: the servers of ind kept by class-r jobs that left
    for their callee and wait for the REPLY class ``sn.syncreply[r]``. While held, a
    server serves nobody: the effective server count ``mi[ind]`` drops by the total
    held there, so an arrival that finds the remaining servers busy waits.

    REACTIONS. A departure of a calling class r from ind (any destination) increments
    ``held[ind][r]`` and does NOT promote a waiting job into the server it vacated
    (State.after_event_station, no_promote). An arrival at ind of the REPLY class of
    a calling class r with ``held[ind][r] > 0`` decrements it and enters service at
    once in the released server, never queueing behind waiting jobs (the reply
    passes through, _handle_arv_reply); its own (typically Immediate) completion then
    promotes as any departure does. A reply that matches no held call is an ordinary
    arrival of its class.

    MEASURES (serial _add_reply_held). The held time integral is added to QLen and to
    Util (divided by the server count) of (ind, r), and left out of RespT, which is
    (QLen - held)/Tput. Tput is unchanged.
    """

    __slots__ = ('on', 'held', 'reply_to', 'servers', 'ist', 'nodes')

    def __init__(self, sn, R: int):
        self.on = False
        self.held = {}
        self.reply_to = {}
        self.servers = {}
        self.ist = {}
        self.nodes = []
        rb = getattr(sn, 'replyblock', None)
        if rb is None or not np.any(np.asarray(rb) > 0):
            return
        rb = np.atleast_2d(np.asarray(rb))
        syncreply = np.asarray(getattr(sn, 'syncreply', np.full(R, -1))).ravel()
        for ind in range(min(int(sn.nnodes), rb.shape[0])):
            if not bool(sn.isstation[ind]) or not np.any(rb[ind] > 0):
                continue
            ist = int(sn.nodeToStation[ind])
            self.nodes.append(ind)
            self.held[ind] = np.zeros(R)
            self.ist[ind] = ist
            self.servers[ind] = float(np.asarray(sn.nservers, dtype=float).ravel()[ist])
            # reply class -> the calling class it releases at this node
            self.reply_to[ind] = {}
            for r in range(R):
                if rb[ind, r] > 0 and r < syncreply.size and int(syncreply[r]) >= 0:
                    self.reply_to[ind][int(syncreply[r])] = r
        self.on = len(self.nodes) > 0

    def is_call(self, ind: int, r: int) -> bool:
        return ind in self.held and r in self.reply_to[ind].values()

    def releases(self, ind: int, s: int) -> int:
        """Calling class whose held server an arriving class-s job releases at ind, or -1."""
        if ind not in self.held:
            return -1
        r = self.reply_to[ind].get(s, -1)
        return r if r >= 0 and self.held[ind][r] > 0 else -1


def _bas_dest_slot(sn, smap: _Smap, jst: int, s: int, bufph_node) -> int:
    """State slot a transferred class-s job enters at station jst: the class slot at a
    buffered-PH node (its phase is drawn when it starts service), otherwise the slot of
    an entry phase drawn from pie."""
    jnd = int(sn.stationToNode[jst])
    off = int(smap.ph_off[jnd, s])
    nph = int(smap.nph[jnd, s])
    if nph <= 1 or (bufph_node is not None and bufph_node[jnd]):
        return off
    return off + _draw_entry_phase(sn, jnd, s, nph)


def _bas_transfer_cascade(bas: _Bas, block: '_Block', nvec, buffers, fromIR, fromIdx, n_dep_only,
                          is_phase, mi, R, sn, smap: _Smap, svcph, bufph_node,
                          is_buf_svc, dep_phase, start_count, preempt_count, xfer_count) -> bool:
    """Move every held job whose target now admits it (see _Bas). Returns True when a
    job moved, so the caller refreshes every propensity."""
    moved = False
    while True:
        cand = []
        for ind in bas.nodes:
            h = bas.held[ind]
            for k in range(h.size):
                if h[k] <= 0:
                    continue
                r, jst, s = bas.dec[ind][k]
                jnd = int(sn.stationToNode[jst])
                probe = int(smap.ph_off[jnd, s])
                src = int(smap.ph_off[ind, r])
                if block.is_blocked(nvec, probe, src, R, smap):
                    continue
                cand.append((ind, k))
        if not cand:
            return moved
        ind, k = cand[int(np.random.random() * len(cand))] if len(cand) > 1 else cand[0]
        r, jst, s = bas.dec[ind][k]
        # the held job leaves from a phase it occupies (uniform over the occupied
        # departure reactions of its class, as the transfer arcs of the serial
        # engine are one per DEP outcome row)
        jjs = []
        for jj in range(n_dep_only):
            if fromIR[jj][0] != ind or fromIR[jj][1] != r or is_phase[jj]:
                continue
            if bufph_node is not None and bufph_node[ind] and is_buf_svc is not None and is_buf_svc[jj]:
                if svcph[ind][r, int(dep_phase[jj])] > 0:
                    jjs.append(jj)
            elif nvec[fromIdx[jj]] > 0:
                jjs.append(jj)
        if not jjs:
            raise LineInternalError('A true-BAS held job of class %d at node %d occupies no phase.'
                                    % (r, ind), error_id='LINE:internal:Invariant')
        jj = jjs[int(np.random.random() * len(jjs))] if len(jjs) > 1 else jjs[0]
        dslot = _bas_dest_slot(sn, smap, jst, s, bufph_node)
        bas.held[ind][k] -= 1.0
        nvec[fromIdx[jj]] -= 1.0
        nvec[dslot] += 1.0
        xfer_count[ind, r] += 1.0
        _update_buffers(jj, nvec, buffers, fromIR, dslot, mi, R, sn, smap, svcph, bufph_node,
                        is_buf_svc, dep_phase, start_count, preempt_count)
        moved = True


def _blocking_sources(sn, block: '_Block', routing, fromIR, n_dep_only, is_phase, smap: _Smap, R: int):
    """(M x R) mask of the non-INF station classes with a departure a full destination can
    refuse (_Block.can at one of its destinations), or None when there is none."""
    if not block.on:
        return None
    _nnz, dest_row, _cdf = routing
    M = int(sn.nstations)
    out = np.zeros((M, R), dtype=bool)
    for k in range(n_dep_only):
        if is_phase[k]:
            continue
        ind, r = fromIR[k]
        if not sn.isstation[ind]:
            continue
        ist = int(sn.nodeToStation[ind])
        if _sched_of(sn, ist) in (SchedStrategy.INF, SchedStrategy.EXT):
            continue
        for d in dest_row[k]:
            jnd = int(smap.node[int(d)])
            jst = int(block.node2st[jnd]) if jnd < block.node2st.size else -1
            if jst >= 0 and block.can[jst, int(smap.cls[int(d)])]:
                out[ist, r] = True
                break
    return out if out.any() else None


# =============================================================================
# Finite capacity regions (DROP rule)
#
# A region constrains an aggregate of the per-class populations of its member
# stations, which is a linear function of the NRM state vector, so admission is
# a multiplicative 0/1 gate on the routing draw. The DROP rule censors the
# refused transition, and censoring an exponential transition is exactly what
# zeroing its share of the propensity does. WAITQ instead parks refused jobs in
# a per-region FIFO, which is extra state the reaction network does not carry,
# so those models are routed to the serial engine and never reach here.
# =============================================================================
class _Fcr:
    """Per-region member nodes and admission caps; mirrors the FCR precompute
    of the serial engine (solver_ssa) and of MATLAB solver_ssa_nrm."""

    __slots__ = ('on', 'member_node', 'class_cap', 'global_cap', 'mem_cap',
                 'sz', 'A', 'b', 'F', 'waitq', 'any_waitq')

    def __init__(self, sn):
        self.on = False
        self.any_waitq = False
        F = int(getattr(sn, 'nregions', 0) or 0)
        if F == 0:
            return
        self.on = True
        self.F = F
        K = sn.nclasses
        M = sn.nstations
        # per (region,class) DROP/WAITQ rule compared BY NAME; DROP destroys, WAITQ parks in the region FIFO.
        self.waitq = np.zeros((F, K), dtype=bool)
        rule = getattr(sn, 'regionrule', None)
        if rule is not None and np.size(rule) > 0:
            from ....lang.base import DropStrategy as _BaseDrop
            drop_id = float(int(_BaseDrop.DROP))
            arr = np.asarray(rule, dtype=float)
            for f in range(F):
                for r in range(K):
                    if arr[f, r] != drop_id:
                        self.waitq[f, r] = True
                        self.any_waitq = True
        self.member_node = np.zeros((F, sn.nnodes), dtype=bool)
        self.class_cap = []
        self.global_cap = np.full(F, np.inf)
        self.mem_cap = np.full(F, np.inf)
        self.sz = []
        self.A = [None] * F
        self.b = [None] * F
        for f in range(F):
            Rmat = np.asarray(sn.region[f], dtype=float)      # M x (K+1)
            # region membership read from sn.regionmembers, not derived from region[f]; see _kb/04-networkstruct.md Python native network.py section.
            memvec = -np.ones(M)
            rmm = getattr(sn, 'regionmaxmem', None)
            if rmm is not None and len(rmm) > f and rmm[f] is not None and len(np.asarray(rmm[f]).ravel()):
                memvec = np.asarray(rmm[f], dtype=float).ravel()
            mask = sn_region_members(sn, f, Rmat, memvec)
            members = np.flatnonzero(mask)
            ccap = np.full(K, np.inf)
            for r in range(K):
                cv = Rmat[members, r]
                cv = cv[cv != -1]
                if cv.size:
                    ccap[r] = cv.min()
            self.class_cap.append(ccap)
            gv = Rmat[members, K]
            gv = gv[gv != -1]
            if gv.size:
                self.global_cap[f] = gv.min()
            if rmm is not None and len(rmm) > f and rmm[f] is not None and len(np.asarray(rmm[f]).ravel()):
                mv = np.asarray(rmm[f], dtype=float).ravel()[members]
                mv = mv[mv != -1]
                if mv.size:
                    self.mem_cap[f] = mv.min()
            self.sz.append(np.asarray(sn.regionsz, dtype=float)[f, :])
            rlc = getattr(sn, 'regionlincon', None)
            if rlc is not None and len(rlc) > f and rlc[f] is not None:
                Af, bf = rlc[f][0], rlc[f][1]
                if Af is not None and np.asarray(Af).size:
                    self.A[f] = np.asarray(Af, dtype=float)
                    self.b[f] = np.asarray(bf, dtype=float).ravel()
            for ist in members:
                self.member_node[f, int(sn.stationToNode[ist])] = True


def _fcr_violates(xn, ccap, gcap, memcap, sz, A, b) -> bool:
    """True if per-class population vector xn breaks any admission constraint."""
    if np.any(xn > ccap) or float(np.sum(xn)) > gcap or float(np.dot(xn, sz)) > memcap:
        return True
    if A is not None:
        return bool(np.any(A.dot(xn) > b))
    return False


def _fcr_region_pop(nvec, member_row, R, smap: _Smap):
    """Per-class population of a region, read off the NRM state vector."""
    x = np.zeros(R)
    for jnd in np.flatnonzero(member_row):
        x += _class_counts(nvec, smap, int(jnd))
    return x


def _fcr_admits(fcr, nvec, src_node, src_class, dst_node, dst_class, R,
                smap: _Smap) -> bool:
    """
    True if a class-dst_class job may enter dst_node, having just left src_node
    as src_class. Only regions containing the destination can refuse the move; a
    move whose source is in the same region frees a slot first, so the departure
    is accounted for before the arrival is tested.
    """
    return _fcr_refusing_region(fcr, nvec, src_node, src_class, dst_node,
                                dst_class, R, smap) < 0


def _fcr_refusing_region(fcr, nvec, src_node, src_class, dst_node, dst_class, R,
                         smap: _Smap) -> int:
    """
    Index of the FIRST region that refuses a class-dst_class job entering
    dst_node, having just left src_node as src_class; -1 if every region admits
    it. Same admission test as :func:`_fcr_admits`, but it names the refusing
    region so the caller can consult that region's DROP/WAITQ rule. Mirrors
    MATLAB fcrRefusingRegion. A src_node < 0 means the mover has no live source
    in the state (a WAITQ release, whose job already left its source when it was
    parked), so no source slot is freed.
    """
    if not fcr.on:
        return -1
    for f in range(fcr.F):
        if not fcr.member_node[f, dst_node]:
            continue   # this region does not constrain the destination
        x = _fcr_region_pop(nvec, fcr.member_node[f], R, smap)
        if src_node >= 0 and fcr.member_node[f, src_node]:
            x[src_class] -= 1.0
        x[dst_class] += 1.0
        if _fcr_violates(x, fcr.class_cap[f], fcr.global_cap[f], fcr.mem_cap[f],
                         fcr.sz[f], fcr.A[f], fcr.b[f]):
            return f
    return -1


def _draw_from_dist(p) -> int:
    """Index drawn from the (unnormalized, nonnegative) weight vector p."""
    tot = float(np.sum(p))
    if tot <= 0.0:
        return 0
    u = np.random.random()
    c = 0.0
    for i in range(len(p)):
        c += p[i] / tot
        if c > u:
            return i
    return len(p) - 1


def _fcr_release_cascade(fcr, nvec, buffers, fcr_buf, mi, R, sn, smap: _Smap,
                         svcph=None, bufph_node=None,
                         start_count=None, preempt_count=None):
    """
    Strict-FIFO head-of-line release of parked WAITQ tokens: admit each region's
    FIFO head while the admission constraints permit, applying the arrival to
    the destination station (entry-phase slot plus buffer join). Mirrors MATLAB
    fcrReleaseCascade. A token encodes (dst_node, dst_class) as dst_node*R +
    dst_class; the entry phase is drawn at release, as a routed arrival draws it.
    Loops until a full pass frees nothing, so a release that frees capacity
    elsewhere cascades. Returns (number admitted, svc_changed).
    """
    released = 0
    svc_changed = False
    progress = True
    while progress:
        progress = False
        for f in range(len(fcr_buf)):
            if not fcr_buf[f]:
                continue
            tok = fcr_buf[f][0]
            dst_node = tok // R
            dst_class = tok % R
            # The parked job already left its source, so admission is tested with
            # the source term absent (src_node = -1).
            if _fcr_refusing_region(fcr, nvec, -1, dst_class, dst_node, dst_class, R, smap) >= 0:
                continue   # head-of-line: this FIFO stays blocked
            if bufph_node is not None and bufph_node[dst_node]:
                # buffered-PH destination lands in the class total slot; entry into service/phase is decided in _apply_arrival_buffer.
                nvec[int(smap.ph_off[dst_node, dst_class])] += 1.0
            else:
                pentry = _entry_probs(sn, dst_node, dst_class, int(smap.nph[dst_node, dst_class]))
                ke = _draw_from_dist(pentry)
                dslot = int(smap.ph_off[dst_node, dst_class]) + ke
                nvec[dslot] += 1.0
            if _apply_arrival_buffer(dst_node, dst_class, nvec, buffers, mi, R, sn, smap,
                                     svcph, bufph_node, start_count, preempt_count):
                svc_changed = True
            del fcr_buf[f][0]
            released += 1
            progress = True
    return released, svc_changed


def _impatience_nrm_ok(sn) -> bool:
    """
    True when the model's balking and reneging are both forms the NRM can
    evaluate off the state vector.

    QUEUE_LENGTH balking is a pure function of the population, so the NRM draws
    it at firing time; EXPECTED_WAIT and COMBINED depend on the mean waiting
    time. Reneging abandons at the aggregate rate (waiting count)*mu, which is
    only correct when patience is memoryless; phase-type patience would need
    each waiting job's remaining phase. The serial engine rejects the same two
    combinations outright.
    """
    from ....lang.base import BalkingStrategy, ImpatienceType
    from ....constants import ProcessType
    bs = getattr(sn, 'balkingStrategy', None)
    if bs is not None and np.size(bs) > 0:
        bad = np.asarray(bs)
        if np.any((bad != 0) & (bad != int(BalkingStrategy.QUEUE_LENGTH))):
            return False
    ic = getattr(sn, 'impatienceClass', None)
    it = getattr(sn, 'impatienceType', None)
    if ic is not None and it is not None and np.size(ic) > 0:
        ic = np.asarray(ic)
        it = np.asarray(it)
        # impatienceType==0 is ambiguous and cannot be tested as `!= EXP` in python; see _kb/07-cross-language-parity.md impatienceType note.
        exp_id = int(ProcessType.EXP.value if hasattr(ProcessType.EXP, 'value')
                     else ProcessType.EXP)
        bad = (ic == int(ImpatienceType.RENEGING)) & (it != 0) & (it != exp_id)
        if np.any(bad):
            return False
    return True


# NRM phase-expansion-exact stations/EXT exclusion; see _kb/06-solver-catalog.md SSA Phase-type service section.
_PHASE_EXACT_SCHED = (
    SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.LPS,
    SchedStrategy.DPS, SchedStrategy.GPS, SchedStrategy.PSPRIO,
    SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO,
    SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO,
    SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT,
)

# The non-preemptive buffered family, whose phase-type service is expanded via
# svcph. LCFSPR is intentionally excluded (see _PHASE_EXACT_SCHED).
_BUFPH_SCHED = (SchedStrategy.FCFS, SchedStrategy.LCFS, SchedStrategy.SIRO,
                SchedStrategy.HOL, SchedStrategy.SEPT, SchedStrategy.LEPT)


def _phase_nrm_ok(sn) -> bool:
    """
    True when every non-exponential service sits at a station whose rate law the
    NRM expands exactly.

    Phase expansion splits the class-level share across a class's phases in the
    ratio kir/nir, which needs only the per-phase populations -- true of the
    INF/PS family, where every job present is in service. The non-preemptive
    buffered family (FCFS/LCFS/SIRO/HOL/SEPT/LEPT) is also expanded, via the
    auxiliary in-service phase multiset svcph (see _BUFPH_SCHED). Preemptive
    LCFSPR (would need the preempted job's phase remembered) and POLLING (a
    controller carries a single in-service job) are excluded and still need the
    serial engine.

    A MAP/MMPP2 service at an FCFS station is excluded too: its draws are chained
    through a per-class memory phase (and, with c > 1, through the landing phase of
    each draw, ctmc/mapc.py), which the svcph multiset has no column for, so the
    NRM would restart every draw from pie and drop the correlation.
    """
    from ....constants import ProcessType
    from ...state.ctmc_ssg import _map_phases_at
    for _ind in range(int(sn.nnodes)):
        if any(_map_phases_at(sn, _ind, _r) > 1 for _r in range(int(sn.nclasses))):
            return False
    pid = getattr(sn, 'procid', None)
    if pid is None or np.size(pid) == 0:
        return True
    pid = np.atleast_2d(np.asarray(pid, dtype=object))
    # ProcessType is a plain Enum here with EXP=1 (not MATLAB's 0); compare via .value, never a bare int cast.
    exp_id = int(ProcessType.EXP.value)
    dis_id = int(ProcessType.DISABLED.value)
    imm_id = int(ProcessType.IMMEDIATE.value)
    for ist in range(min(pid.shape[0], int(sn.nstations))):
        for r in range(min(pid.shape[1], int(sn.nclasses))):
            v = pid[ist, r]
            if v is None or (isinstance(v, float) and np.isnan(v)):
                continue
            vid = int(v.value) if hasattr(v, 'value') else int(v)
            # An immediate class carries no (D0,D1) and is simulated as a fast
            # exponential (see _refresh_phase_fields), so it is single-phase.
            if vid in (exp_id, dis_id, imm_id):
                continue
            if _sched_of(sn, ist) not in _PHASE_EXACT_SCHED:
                return False
    return True


def _cache_nrm_ok(sn) -> bool:
    """True for every Cache node. The NRM models a cache access as an immediate
    state-dependent class switch (read -> hit/miss/retrieval) at the cache node,
    applying the same replacement logic as State.afterEventCache to the cache
    contents carried alongside the buffers, INCLUDING the retrieval (delayed-hit)
    system: a miss for an item not yet being fetched begins a retrieval (the job
    is routed to the fetch queue and returns to complete the miss), and a
    concurrent request for an item already being fetched is absorbed as a delayed
    hit -- matching the serial engine's sample-path semantics."""
    return True


def _fcr_nrm_ok(sn) -> bool:
    """
    True: finite capacity regions are supported under both rules. DROP is
    reproduced by censoring the refused transition; WAITQ parks the refused job
    in a per-region FIFO carried explicitly by the NRM engine
    (:func:`_fcr_release_cascade`) and admits it head-of-line as capacity frees.
    No region rule forces a serial fallback. Kept as a predicate so the dispatch
    structure mirrors MATLAB solver_ssa_analyzer.fcrNrmOK.
    """
    return True


def _oi_pos_rates(mu_fun, G, c):
    """
    Per-position (Delta_mu, ejected class) of the ordered list c, skipping the
    positions that receive no service. Shared by the rate law and the departure
    rewrite so both split the completion the same way.
    """
    from ...state.after_event_station import passAndSwap
    out = []
    c0 = [int(x) - 1 for x in c]           # 0-based classes for svcRateFun
    mu_prev = 0.0                          # mu of the empty prefix is 0
    for p in range(len(c)):
        mu_cur = float(mu_fun(c0[:p + 1]))
        ratep = mu_cur - mu_prev
        mu_prev = mu_cur
        if ratep <= 0:
            continue                       # position p receives no service
        _cnew, dep_class, _chain = passAndSwap(list(c), p, G)
        out.append((p, ratep, int(dep_class)))
    return out


def _oi_param(sn, ind):
    """(svcRateFun, swapGraph) of an order-independent / pass-and-swap node."""
    npj = sn.nodeparam[ind] if (getattr(sn, 'nodeparam', None) is not None
                                and ind in sn.nodeparam) else None
    mu_fun = npj.get('svcRateFun') if isinstance(npj, dict) else None
    G = npj.get('swapGraph') if isinstance(npj, dict) else None
    if mu_fun is None:
        raise ValueError('PAS/OI station has no service rate function mu(c); '
                         'set it via set_service(lambda c: ...).')
    return mu_fun, G


def _pas_in_svc(sn, ind: int, c, r: int) -> int:
    """
    Number of class-r (0-based) jobs in service at a PAS/OI station holding the
    ordered list c: the positions whose marginal rate increment Delta_mu is
    positive. Mirrors the sir that the PAS branch of State.toMarginal reports,
    which is what solver_ctmc_analyzer divides by the server count.

    The class counted is the one AT the position, not the one pass-and-swap
    would eject, so no swap graph enters here. Counting positions rather than
    rate shares is what makes a job served by several server types count once
    instead of 1/rate.
    """
    if len(c) == 0:
        return 0
    mu_fun, _G = _oi_param(sn, ind)
    c0 = [int(x) - 1 for x in c]           # 0-based classes for svcRateFun
    n = 0
    mu_prev = 0.0
    for p in range(len(c)):
        mu_cur = float(mu_fun(c0[:p + 1]))
        if mu_cur - mu_prev > 0 and c0[p] == r:
            n += 1
        mu_prev = mu_cur
    return n


def _oirate(mu_fun, G, c, r: int) -> float:
    """
    Aggregate class-r (0-based) departure rate of an order-independent station
    holding the ordered list c. Mirrors the DEP branch of
    after_event_station_pas: every position contributes its own service token at
    Delta_mu, and pass-and-swap decides which class actually leaves.
    """
    if len(c) == 0:
        return 0.0
    return float(sum(rp for (_p, rp, dep) in _oi_pos_rates(mu_fun, G, c)
                     if dep == r + 1))


def _oi_depart(sn, ind: int, buf, r: int):
    """
    Apply the pass-and-swap rewrite for a class-r (0-based) departure at OI
    station ind. The completing position is drawn among those whose
    pass-and-swap ejects class r, weighted by that position's own Delta_mu --
    the same split after_event_station_pas enumerates.
    """
    from ...state.after_event_station import passAndSwap
    mu_fun, G = _oi_param(sn, ind)
    c = list(buf)
    cand = [(p, rp) for (p, rp, dep) in _oi_pos_rates(mu_fun, G, c) if dep == r + 1]
    if not cand:
        return deque(c)   # this class cannot depart from the current list
    u = np.random.random() * sum(rp for (_p, rp) in cand)
    acc = 0.0
    pick = cand[-1][0]
    for (p, rp) in cand:
        acc += rp
        if u < acc:
            pick = p
            break
    cnew, _dep, _chain = passAndSwap(c, pick, G)
    return deque(int(x) for x in cnew)


# =============================================================================
# Round-robin routing pointers
#
# The pointer that RROBIN/WRROBIN walk is a per-(node,class) local variable, not
# a population, and no rate depends on it: it only decides where a departure
# goes. In a generator that makes it a genuine extra state dimension, but a
# simulator carries it as auxiliary state alongside the buffers, which is what
# happens here -- so it must NOT enter the reaction network.
# after_event_router advances the pointer on the departure and the routing
# closure then reads state_AFTER, so the destination used is the one the pointer
# lands on: advance first, then select.
# =============================================================================
class _Rr:
    """
    Per-(node,class) round-robin cycles and pointers, seeded from the initial
    state. RROBIN's state slot holds a destination NODE INDEX, WRROBIN's a
    POSITION in the weighted cycle (destinations repeated by weight), matching
    _update_rrobin_pointer. Positions are 0-based here.
    """

    def __init__(self, sn, state):
        from ....constants import RoutingStrategy
        self.on = False
        self.isrr = {}
        self.cycle = {}
        self.pos = {}
        if getattr(sn, 'routing', None) is None:
            return
        rr_val = int(RoutingStrategy.RROBIN.value)
        wrr_val = int(RoutingStrategy.WRROBIN.value)
        R = sn.nclasses
        for ind in range(sn.nnodes):
            for r in range(R):
                v = sn.routing[ind, r]
                if v is None:
                    continue
                v = int(v.value) if hasattr(v, 'value') else int(v)
                if v not in (rr_val, wrr_val):
                    continue
                is_wrr = (v == wrr_val)
                cyc = self._cycle_of(sn, ind, r, is_wrr)
                if cyc is None or len(cyc) == 0:
                    continue
                self.on = True
                self.isrr[(ind, r)] = True
                self.cycle[(ind, r)] = list(cyc)
                self.pos[(ind, r)] = self._seed(sn, state, ind, r, cyc, is_wrr)

    @staticmethod
    def _cycle_of(sn, ind, r, is_wrr):
        # WRROBIN cycle comes from nodeparam; plain RROBIN derives it from the connection matrix instead.
        if is_wrr:
            from ...state.routing_pointer import wrr_weighted_outlinks
            wol = wrr_weighted_outlinks(sn, ind, r)
            if wol:
                return wol
        nparam = (sn.nodeparam[ind] if getattr(sn, 'nodeparam', None) is not None
                  and ind in sn.nodeparam else None)
        if isinstance(nparam, dict):
            entry = nparam.get(r)
            if isinstance(entry, dict):
                ol = entry.get('outlinks')
                if ol is not None and len(ol) > 0:
                    return list(ol)
            ol = nparam.get('outlinks')
            if ol is not None and r < len(ol):
                cand = np.atleast_1d(ol[r])
                if len(cand) > 0:
                    return [int(x) for x in cand]
        # The class-aware routing table is the authority: connmatrix aggregates
        # over classes, so on a node whose classes have different destinations it
        # offers nodes this class cannot reach and the pointer lands off its own
        # candidate set. Where every class shares the node's connections the two
        # agree, so this only narrows the cycle where connmatrix was wrong.
        rtn = getattr(sn, 'rtnodes', None)
        if rtn is not None:
            rtn = np.asarray(rtn)
            R = sn.nclasses
            row_off = ind * R + r
            if 0 <= row_off < rtn.shape[0]:
                dests = []
                for jnd in range(sn.nnodes):
                    lo, hi = jnd * R, (jnd + 1) * R
                    if hi <= rtn.shape[1] and float(np.sum(rtn[row_off, lo:hi])) > 0:
                        dests.append(int(jnd))
                if dests:
                    return dests
        cm = getattr(sn, 'connmatrix', None)
        if cm is not None:
            cm = np.asarray(cm)
            if ind < cm.shape[0]:
                return [int(x) for x in np.flatnonzero(cm[ind, :] > 0)]
        return None

    @staticmethod
    def _seed(sn, state, ind, r, cyc, is_wrr):
        # pointer seeded from the initial state slot when available (full state layout only); native aggregate state starts the cycle at 0.
        R = sn.nclasses
        nvars = getattr(sn, 'nvars', None)
        if nvars is None or not sn.isstateful[ind]:
            return 0
        try:
            st = state[int(sn.nodeToStateful[ind])]
            if st is None:
                return 0
            st = np.atleast_2d(np.asarray(st, dtype=float))
            slot = int(np.sum(np.asarray(nvars[ind]).flatten()[:R + r + 1])) - 1
            if slot < 0 or slot >= st.shape[1]:
                return 0
            v = st[0, slot]
        except (TypeError, KeyError, IndexError):
            return 0
        if is_wrr:
            # a POSITION in the weighted cycle, stored 1-based by
            # _update_rrobin_pointer
            iv = int(round(v))
            return iv - 1 if 1 <= iv <= len(cyc) else 0
        # a destination NODE INDEX
        for j, d in enumerate(cyc):
            if int(d) == int(round(v)):
                return j
        return 0


def _rr_next(rr: _Rr, ind: int, r: int) -> int:
    """Advance the pointer cyclically and return the destination it lands on."""
    cyc = rr.cycle[(ind, r)]
    p = rr.pos[(ind, r)]
    p = 0 if p >= len(cyc) - 1 else p + 1
    rr.pos[(ind, r)] = p
    return int(cyc[p])


# =============================================================================
# Common setup: stoichiometry, initial state, buffers, propensities
# =============================================================================
def _build_nrm_problem(sn):
    """
    Build the stoichiometry matrix S, reaction-to-(node,class) maps, the initial
    aggregate state nvec0 and per-node buffers, the per-station rates / server
    counts, the propensity functions a[j](X, bufs) and their dependency sets D.

    Mirrors the shared front-end of Solver_ssa_nrm / Solver_ssa_nrm_space.
    """
    R = sn.nclasses
    I = sn.nnodes
    epstol = GlobalConstants.Zero

    # The full (MATLAB/JAR) state layout encodes the buffer order and the phase
    # of every job explicitly and needs phasessz/phaseshift to decode; the native
    # Python NetworkStruct instead stores the aggregate per-class marginal, which
    # is exactly R wide (Network._refresh_state writes one entry per class). The
    # layout is therefore decided by the ROW WIDTH, not by phasessz being
    # populated: refresh_struct sets phasessz unconditionally (all-ones when no
    # class is phase-type), so testing it classified every phase-type native
    # model as full-state and handed a per-class marginal to toMarginalAggr,
    # which read it as phase counts and collapsed the whole population onto
    # class 0. A full-state row whose width happens to equal R has all-ones
    # phasessz and no buffer section, so the two decodings coincide there and
    # reading it as native is exact.
    def _is_full_state(state_row) -> bool:
        return int(np.atleast_2d(np.asarray(state_row, dtype=float)).shape[1]) != R
    # mu/phi/pie/phasessz derived from sn.proc (not natively populated by getStruct) and restored afterwards so the mutation does not leak.
    from ..ctmc.handler import _refresh_phase_fields
    _refresh_phase_fields(sn, immediate_as_rate=True)

    smap = _Smap(sn, I, R)
    nph, ph_off, NS = smap.nph, smap.ph_off, smap.NS

    # buffered phase-type service: see _kb/06-solver-catalog.md SSA svcph auxiliary-structure section.
    bufph_class = np.zeros((I, R), dtype=bool)
    for ind in range(I):
        if sn.isstation[ind] and _sched_of(sn, int(sn.nodeToStation[ind])) in _BUFPH_SCHED:
            for r in range(R):
                if int(nph[ind, r]) > 1:
                    bufph_class[ind, r] = True
    bufph_node = np.any(bufph_class, axis=1)
    maxnph = int(np.max(nph)) if nph.size else 1

    # Cache nodes modeled as an immediate state-dependent class switch; see _kb/06-solver-catalog.md SSA Cache nodes section.
    is_cache_node = np.zeros(I, dtype=bool)
    is_cache_read = np.zeros((I, R), dtype=bool)
    cache_retr_dest = np.full((I, R), -1, dtype=int)
    for ind in range(I):
        if sn.nodetype[ind] == NodeType.CACHE:
            is_cache_node[ind] = True
            npm = sn.nodeparam[ind]
            pread_c = _np_get(npm, 'pread', None)
            hitcl_c = np.atleast_1d(_np_get(npm, 'hitclass', []))
            _rci_raw = _np_get(npm, 'retrieval_class_indices', None)
            rci_set = set(int(x) for x in list(_rci_raw)) if _rci_raw is not None and len(_rci_raw) else set()
            rci_set = set(x for x in rci_set if x >= 0)
            for r in range(R):
                pr = pread_c[r] if (pread_c is not None and r < len(pread_c)) else None
                hc = int(hitcl_c[r]) if r < len(hitcl_c) else -1
                if pr is not None:
                    pr_a = np.atleast_1d(np.asarray(pr, dtype=float))
                    # hitclass/missclass are 0-indexed class indices, -1 = none.
                    if pr_a.size > 0 and not np.any(np.isnan(pr_a)) and (hc >= 0 or r in rci_set):
                        is_cache_read[ind, r] = True
            # BEGUN-retrieval destination slot resolved once from rtnodes (the retrieval class's cache row).
            for rc in rci_set:
                row = np.asarray(sn.rtnodes[ind * R + rc, :]).ravel()
                nz = np.nonzero(row > 0)[0]
                if nz.size > 0:
                    dslot = int(nz[0])
                    jnd = dslot // R
                    s = dslot % R
                    cache_retr_dest[ind, rc] = int(ph_off[jnd, s])

    # polling controllers track only controller state, not per-job phase, so phase-type service at a polling station is rejected, not mis-modeled.
    poll_info = {}
    is_poll = np.zeros(I, dtype=bool)
    poll_on = False
    for ind in range(I):
        if not sn.isstation[ind]:
            continue
        ist = int(sn.nodeToStation[ind])
        if _sched_of(sn, ist) != SchedStrategy.POLLING:
            continue
        pinfo = polling_info(sn, ind)
        if pinfo.get('ext'):
            from ...sn import sn_polling_extension
            pext = sn_polling_extension(sn) or 'PollingTable'
            raise LineUnsupportedError(
                "The 'nrm' engine has no reaction form for the %s polling extension. "
                "Use options.method='serial'." % pext, error_id='LINE:unsupported:' + pext)
        polling_require_ph(pinfo)
        poll_info[ind] = pinfo
        is_poll[ind] = True
        poll_on = True
        for r in range(R):
            if int(nph[ind, r]) > 1:
                raise ValueError(
                    'NRM polling supports exponential service only; station %d '
                    'class %d has phase-type service. Use method="serial".'
                    % (ist, r))

    # --- Stoichiometry & reaction mapping (self-loops included) --------------
    Srows_l: List[np.ndarray] = []
    fromIdx: List[int] = []
    fromIR: List[Tuple[int, int]] = []
    toIdx: List[List[int]] = []
    probIR: List[List[float]] = []
    dep_phase: List[int] = []       # service phase each departure reaction consumes
    is_buf_svc: List[bool] = []     # departure reaction of a buffered-PH class (reads svcph)
    is_cache_rx: List[bool] = []    # cache-access reaction (read -> hit/miss at a cache node)
    cache_hit_slot: List[int] = []  # nvec slot the hit-class job is produced into
    cache_miss_slot: List[int] = [] # nvec slot the miss-class job is produced into

    rtnodes = (np.asarray(sn.rtnodes) if sn.rtnodes is not None
               else np.zeros((I * R, I * R)))
    isslc = np.asarray(sn.isslc).flatten() if sn.isslc is not None else np.zeros(R)

    # departure reactions per (node,class,phase) fire at mu(k)*phi(k); the destination draw carries routing-prob * entry-phase-prob.
    k = 0
    for ind in range(I):
        for r in range(R):
            for kk in range(int(nph[ind, r])):
                fromIR.append((ind, r))
                # cache access: consume the read-class job, resolve hit/miss and contents update at firing via _cache_access; no static routing for the read class.
                if is_cache_read[ind, r]:
                    npm = sn.nodeparam[ind]
                    hitcl = np.atleast_1d(_np_get(npm, 'hitclass', []))
                    misscl = np.atleast_1d(_np_get(npm, 'missclass', []))
                    fromIdx.append(int(ph_off[ind, r]))
                    is_buf_svc.append(False)
                    dep_phase.append(kk)
                    toIdx.append([])
                    probIR.append([])
                    row = np.zeros(NS)
                    row[int(ph_off[ind, r])] = -1.0
                    Srows_l.append(row)
                    is_cache_rx.append(True)
                    cache_hit_slot.append(int(ph_off[ind, int(hitcl[r])]))
                    cache_miss_slot.append(int(ph_off[ind, int(misscl[r])]))
                    k += 1
                    continue
                is_cache_rx.append(False)
                cache_hit_slot.append(0)
                cache_miss_slot.append(0)
                # buffered-PH source departure: only in-service jobs carry a phase (tracked in svcph); nvec's total slot is decremented whichever phase completed.
                if bufph_class[ind, r]:
                    fromIdx.append(int(ph_off[ind, r]))
                    is_buf_svc.append(True)
                else:
                    fromIdx.append(int(ph_off[ind, r]) + kk)
                    is_buf_svc.append(False)
                dep_phase.append(kk)
                toIdx.append([])
                probIR.append([])
                row = np.zeros(NS)
                if isslc[r]:
                    row[fromIdx[k]] = -np.inf
                else:
                    row[fromIdx[k]] = -1.0
                    rt_row = _immfeed_route_row(sn, rtnodes, ind, r, R, I)
                    for jnd in range(I):
                        for s in range(R):
                            p = rt_row[jnd * R + s]
                            if p <= 0:
                                continue
                            if bufph_class[jnd, s]:
                                # buffered-PH destination arrival collapses to the total slot; service entry and phase are decided at firing from server occupancy and pie.
                                dslot = int(ph_off[jnd, s])
                                toIdx[k].append(dslot)
                                probIR[k].append(float(p))
                                row[dslot] += p
                                continue
                            pentry = _entry_probs(sn, jnd, s, int(nph[jnd, s]))
                            for ke in range(int(nph[jnd, s])):
                                if pentry[ke] <= 0:
                                    continue
                                dslot = int(ph_off[jnd, s]) + ke
                                toIdx[k].append(dslot)
                                probIR[k].append(float(p * pentry[ke]))
                                row[dslot] += p * pentry[ke]
                    # A class routed back to its own slot with probability one
                    # (a closed class that self-loops at a node, without being a
                    # SelfLoopingClass) nets to a zero column. A zero column has
                    # no negative entry, so the reaction dropped out of its OWN
                    # dependency set, its firing time never advanced, and every
                    # sample was spent firing it at one instant while the other
                    # classes froze. Mark it like the isslc self-loop above; the
                    # marker is cleared once the dependencies are built.
                    if row[fromIdx[k]] >= 0.0:
                        row[fromIdx[k]] = -np.inf
                Srows_l.append(row)
                k += 1
    n_dep_only = k          # departure reactions occupy 0..n_dep_only-1

    # phase-transition reactions move a job between its own service phases (D0 off-diagonal); they never leave the node.
    phase_rx = []           # (reaction index, from phase, to phase, rate)
    for ind in range(I):
        if not sn.isstation[ind]:
            continue
        ist = int(sn.nodeToStation[ind])
        for r in range(R):
            if int(nph[ind, r]) <= 1:
                continue
            proc_ir = (sn.proc[ist][r] if (sn.proc is not None and ist < len(sn.proc)
                                           and r < len(sn.proc[ist])) else None)
            # _refresh_phase_fields normalizes every enabled process to
            # [D0, D1]; anything else carries no D0 off-diagonal to expand.
            if not isinstance(proc_ir, (list, tuple)) or len(proc_ir) < 2:
                continue
            D0 = np.atleast_2d(np.asarray(proc_ir[0], dtype=float))
            if D0.shape[0] < int(nph[ind, r]) or np.any(np.isnan(D0)):
                continue
            for ka in range(int(nph[ind, r])):
                for kb in range(int(nph[ind, r])):
                    if ka == kb or D0[ka, kb] <= 0:
                        continue
                    fromIR.append((ind, r))
                    dep_phase.append(0)
                    toIdx.append([])
                    probIR.append([])
                    row = np.zeros(NS)
                    if bufph_class[ind, r]:
                        # buffered-PH phase transition changes svcph only (nvec, the class total, is untouched), so its stoichiometry column is all zeros.
                        fromIdx.append(int(ph_off[ind, r]))
                    else:
                        fromIdx.append(int(ph_off[ind, r]) + ka)
                        row[int(ph_off[ind, r]) + ka] = -1.0
                        row[int(ph_off[ind, r]) + kb] = 1.0
                    Srows_l.append(row)
                    phase_rx.append((k, ka, kb, float(D0[ka, kb])))
                    k += 1

    Srows = (np.asarray(Srows_l) if Srows_l else np.zeros((0, NS)))
    num = k                 # departure + phase-transition reactions
    is_phase = np.zeros(num, dtype=bool)
    phase_rate = np.zeros(num)
    phase_from = np.zeros(num, dtype=int)   # source phase of a phase-transition reaction
    phase_to = np.zeros(num, dtype=int)     # target phase of a phase-transition reaction
    for (rx, ka, kb, rate) in phase_rx:
        is_phase[rx] = True
        phase_rate[rx] = rate
        phase_from[rx] = ka
        phase_to[rx] = kb

    # reneging: waiting jobs abandon at impatienceMu; all-zero-column (-1 at source slot), not a throughput event; single-phase (non-exp only at INF/PS).
    n_dep = k               # departure + phase-transition reactions
    renege_rx = []          # (reaction index, node, class, mu)
    ic = getattr(sn, 'impatienceClass', None)
    if ic is not None and np.size(ic) > 0:
        from ....lang.base import ImpatienceType
        ic = np.asarray(ic)
        mu_all = np.asarray(sn.impatienceMu, dtype=float)
        extra = []
        for ist in range(sn.nstations):
            ind = int(sn.stationToNode[ist])
            for r in range(R):
                if ic[ist, r] == int(ImpatienceType.RENEGING) and mu_all[ist, r] > 0:
                    row = np.zeros(NS)
                    slot = int(ph_off[ind, r])
                    row[slot] = -1.0   # abandons and leaves the system
                    extra.append(row)
                    fromIdx.append(slot)
                    fromIR.append((ind, r))
                    toIdx.append([])
                    probIR.append([])
                    renege_rx.append((k, ind, r, float(mu_all[ist, r])))
                    k += 1
        if extra:
            Srows = np.vstack([Srows, np.asarray(extra)])

    # retrial: orbit retries at retrialMu, succeeds only if a server is free, else no-op; all-zero stoichiometry column, dependency set given explicitly.
    retry_rx = []           # (reaction index, node, class, mu)
    rproc = getattr(sn, 'retrialProc', None)
    if rproc is not None:
        rmu = np.asarray(getattr(sn, 'retrialMu', np.zeros((sn.nstations, R))), dtype=float)
        extra = []
        for ist in range(sn.nstations):
            if ist >= len(rproc) or not any(p is not None for p in rproc[ist]):
                continue
            ind = int(sn.stationToNode[ist])
            for r in range(R):
                if rmu[ist, r] > 0:
                    extra.append(np.zeros(NS))   # a retry moves no job between nodes
                    fromIdx.append(int(ph_off[ind, r]))
                    fromIR.append((ind, r))
                    toIdx.append([])
                    probIR.append([])
                    retry_rx.append((k, ind, r, float(rmu[ist, r])))
                    k += 1
        if extra:
            Srows = np.vstack([Srows, np.asarray(extra)])

    # polling switchover appended as a zero-stoichiometry reaction per node with a timed switchover; immediate switchovers fold into the enclosing event.
    poll_sw_node_of = {}     # reaction index -> polling node
    if poll_on:
        extra = []
        for ind in range(I):
            pinfo = poll_info.get(ind)
            if pinfo is None or not bool(np.any(pinfo['has_sw'])):
                continue
            extra.append(np.zeros(NS))   # a switchover moves no job
            fromIdx.append(int(ph_off[ind, 0]))   # sentinel slot; never read as a class
            fromIR.append((ind, 0))
            toIdx.append([])
            probIR.append([])
            poll_sw_node_of[k] = ind
            k += 1
        if extra:
            Srows = np.vstack([Srows, np.asarray(extra)])

    # pad phase flags/rates over the appended renege/retry reactions so every per-reaction array shares one index.
    is_phase = np.concatenate([is_phase, np.zeros(k - num, dtype=bool)])
    phase_rate = np.concatenate([phase_rate, np.zeros(k - num)])
    phase_from = np.concatenate([phase_from, np.zeros(k - num, dtype=int)])
    phase_to = np.concatenate([phase_to, np.zeros(k - num, dtype=int)])
    dep_phase = dep_phase + [0] * (k - num)
    is_buf_svc = np.concatenate([np.asarray(is_buf_svc, dtype=bool),
                                 np.zeros(k - len(is_buf_svc), dtype=bool)])
    is_cache_rx = np.concatenate([np.asarray(is_cache_rx, dtype=bool),
                                  np.zeros(k - len(is_cache_rx), dtype=bool)])
    cache_hit_slot = np.concatenate([np.asarray(cache_hit_slot, dtype=int),
                                     np.zeros(k - len(cache_hit_slot), dtype=int)])
    cache_miss_slot = np.concatenate([np.asarray(cache_miss_slot, dtype=int),
                                      np.zeros(k - len(cache_miss_slot), dtype=int)])

    is_renege = np.zeros(k, dtype=bool)
    renege_mu = np.zeros(k)
    for (rx, _ind, _r, mu) in renege_rx:
        is_renege[rx] = True
        renege_mu[rx] = mu
    is_retry = np.zeros(k, dtype=bool)
    retry_mu = np.zeros(k)
    for (rx, _ind, _r, mu) in retry_rx:
        is_retry[rx] = True
        retry_mu[rx] = mu
    is_poll_sw = np.zeros(k, dtype=bool)
    poll_sw_node = np.full(k, -1, dtype=int)
    for rx, ind in poll_sw_node_of.items():
        is_poll_sw[rx] = True
        poll_sw_node[rx] = ind

    S = Srows.T  # NS x numReactions

    # --- Initial state vector and per-node buffers ---------------------------
    nvec0 = np.zeros(NS)
    buffers0: List[deque] = [deque() for _ in range(I)]
    # a cache node's buffers slot carries cache CONTENTS (not a queueing buffer); any valid ordered placement is a correct warm start.
    for ind in range(I):
        if is_cache_node[ind]:
            npm = sn.nodeparam[ind]
            tcc = int(_np_get(npm, 'total_cache_capacity', 0) or 0)
            if tcc <= 0:
                tcc = int(np.sum(np.atleast_1d(_np_get(npm, 'itemcap', [0]))))
            # with retrieval, contents, a per-item occupancy bitmap then block B (per-retrieval-class merged-request counts, State.spaceCache); both start empty.
            rsc = _np_get(npm, 'retrieval_system_capacity', 0)
            if rsc is not None and np.any(np.atleast_1d(np.asarray(rsc, dtype=float)) > 0):
                nitems = int(_np_get(npm, 'nitems', 0) or 0)
                from ...state.ctmc_ssg import cache_retrieval_class_map
                nrc = len(cache_retrieval_class_map(sn, ind)[0])
                buffers0[ind] = list(range(1, tcc + 1)) + [0] * (nitems + nrc)
            else:
                buffers0[ind] = list(range(1, tcc + 1))
    # svcph0[ind][r,k]: in-service phase multiset per buffered-PH node, filled once the waiting buffer is known; see _kb/06-solver-catalog.md SSA svcph.
    svcph0: List[Optional[np.ndarray]] = [
        (np.zeros((R, maxnph)) if bufph_node[ind] else None) for ind in range(I)]
    for ind in range(I):
        if sn.isstateful[ind]:
            isf = int(sn.nodeToStateful[ind])
            state_i = sn.state[isf]
            if state_i is None:
                raise LineInternalError("State matrix for stateful node %d is null" % ind, error_id='LINE:internal:Invariant')
            state_i = np.atleast_2d(np.asarray(state_i, dtype=float))

            full_state = _is_full_state(state_i)
            if full_state:
                _, nir = toMarginalAggr(sn, ind, state_i)
            else:
                # native representation: the row already holds per-class counts
                nir = state_i[0, :R]
            nir = np.atleast_1d(np.asarray(nir).flatten())

            for r in range(R):
                v = nir[r] if r < nir.shape[0] else 0.0
                if np.isinf(v):
                    if sn.nodetype[ind] == NodeType.SOURCE:
                        v = 1.0
                    else:
                        raise LineUnsupportedError("Infinite population error.", error_id='LINE:unsupported:OpenClass')
                # class population spread over phases via entry pie (phase a job starts service in); buffered-PH keeps its total in slot 0, detail in svcph0.
                if int(nph[ind, r]) <= 1 or bufph_class[ind, r]:
                    nvec0[int(ph_off[ind, r])] = v
                else:
                    pe = _entry_probs(sn, ind, r, int(nph[ind, r]))
                    left = v
                    for ke in range(int(nph[ind, r])):
                        if ke == int(nph[ind, r]) - 1:
                            take = left
                        else:
                            take = min(left, float(round(v * pe[ke])))
                        nvec0[int(ph_off[ind, r]) + ke] = take
                        left -= take

            # buffers filled from the raw state vector where the full layout carries them; native repr starts them empty (init places jobs at reference stations).
            ist = int(sn.nodeToStation[ind])
            # Only stations have FCFS/LCFS scheduling; skip non-station stateful
            # nodes such as RROBIN dispatchers/Routers and Caches (ist == -1).
            if ist >= 0 and not full_state and _sched_of(sn, ist) in _LIST_SCHED:
                # A list station's rate law needs len(buf)==total. Seed it class-ascending: one
                # equivalent multiset_perms row, which affects only the initial transient.
                for r2 in range(R):
                    buffers0[ind].extend(
                        [r2 + 1] * int(round(_class_pop(nvec0, smap, ind, r2))))
            if ist >= 0 and full_state and _sched_of(sn, ist) in _INIT_BUFFERED_SCHED:
                sumK = int(np.sum(np.asarray(sn.phasessz[ist]).flatten()))
                sumNvars = int(np.sum(np.asarray(sn.nvars[ind]).flatten())) if sn.nvars is not None else 0
                bufCols = state_i.shape[1] - sumK - sumNvars
                if _sched_of(sn, ist) in _LIST_SCHED:
                    # PAS/OI stores the full ordered list left-aligned, oldest first, already in NRM order (copied verbatim).
                    for pos in range(bufCols):
                        classId = int(round(state_i[0, pos]))
                        if 1 <= classId <= R:
                            buffers0[ind].append(classId)
                elif _sched_of(sn, ist) in _COUNT_BUFFERED_SCHED:
                    # SIRO/SEPT/LEPT's unordered per-class counts are expanded into the NRM's ordered list; order within it is immaterial for these disciplines.
                    for r2 in range(min(R, bufCols)):
                        buffers0[ind].extend([r2 + 1] * int(round(state_i[0, r2])))
                else:
                    # FCFS/HOL/LCFS keep an ordered list of class ids
                    for pos in range(bufCols):
                        classId = int(round(state_i[0, pos]))
                        if 1 <= classId <= R:
                            buffers0[ind].append(classId)  # addLast
                        # classId == 0 means empty position, skip

            # in-service phase multiset seeded from class-total-minus-waiting, phases drawn from pie; only in-service jobs get a phase.
            if bufph_node[ind]:
                for r in range(R):
                    waiting_r = sum(1 for cl in buffers0[ind] if cl == r + 1)
                    tot_r = float(nir[r]) if r < nir.shape[0] else 0.0
                    insvc_r = max(0.0, tot_r - waiting_r)
                    if int(nph[ind, r]) <= 1:
                        svcph0[ind][r, 0] = insvc_r
                    else:
                        pe = _entry_probs(sn, ind, r, int(nph[ind, r]))
                        left = insvc_r
                        for ke in range(int(nph[ind, r])):
                            if ke == int(nph[ind, r]) - 1:
                                take = left
                            else:
                                take = min(left, float(round(insvc_r * pe[ke])))
                            svcph0[ind][r, ke] = take
                            left -= take

    # --- Per-node rates and server counts ------------------------------------
    mi = np.zeros(I)
    rates = np.zeros((I, R))
    for ind in range(I):
        if sn.isstation[ind]:
            ist = int(sn.nodeToStation[ind])
            for r in range(R):
                muir = sn.rates[ist, r]
                if not np.isnan(muir):
                    rates[ind, r] = muir
            mi[ind] = sn.nservers[ist]
        else:
            for r in range(R):
                rates[ind, r] = GlobalConstants.Immediate
            mi[ind] = GlobalConstants.MaxInt
        if np.isinf(mi[ind]):
            mi[ind] = GlobalConstants.MaxInt

    # limited load-dependent scaling multiplies the aggregate service rate by ntot; default 1 (inert) without load dependence.
    lldMat = getattr(sn, 'lldscaling', None)
    if lldMat is not None and not isinstance(lldMat, np.ndarray):
        lldMat = np.asarray(lldMat)
    if lldMat is not None and (lldMat.ndim < 2 or lldMat.size == 0):
        lldMat = None
    lldlimit = lldMat.shape[1] if lldMat is not None else 0

    def _lldfac(ist, ntot):
        if lldMat is None or ntot < 1:
            return 1.0
        idx = int(min(int(round(ntot)), lldlimit)) - 1
        if 0 <= ist < lldMat.shape[0] and 0 <= idx < lldMat.shape[1]:
            return float(lldMat[ist, idx])
        return 1.0

    # class-dependent scaling maps the per-class population vector to a 1xR rate-scaling vector, evaluated per firing.
    cdCell = getattr(sn, 'cdscaling', None)
    # joint-dependent (non-product-form eta_i) scaling; folded multiplicatively
    # into the same firing-rate factor as class dependence.
    jdCell = getattr(sn, 'jdscaling', None)

    def _one_fac(cell, ist, nvec, r):
        if cell is None:
            return 1.0
        fn = (cell.get(ist, None) if isinstance(cell, dict)
              else (cell[ist] if ist < len(cell) else None))
        if not callable(fn):
            return 1.0
        v = np.atleast_1d(np.asarray(
            fn(np.asarray(nvec, dtype=float).flatten()), dtype=float)).flatten()
        return float(v[min(int(r), v.size - 1)])

    def _cdfac(ist, nvec, r):
        # class-r rate-scaling factor: product of the class- and joint-dependence
        # handles' class-r components, 1 when neither is declared.
        return _one_fac(cdCell, ist, nvec, r) * _one_fac(jdCell, ist, nvec, r)

    # Normalized per-class weights of the DPS/GPS-family stations.
    wnorm = _build_sched_weights(sn, R)

    # service-process event rate: mu(k)*phi(k) for a departure, D0(k,k') for a phase change; reduces to the exponential rate for a single-phase class.
    rate_of = np.zeros(len(fromIdx))
    for j in range(len(fromIdx)):
        ind, r = fromIR[j]
        if j < num and is_phase[j]:
            rate_of[j] = phase_rate[j]
        elif j < num and sn.isstation[ind] and int(nph[ind, r]) > 1:
            ist = int(sn.nodeToStation[ind])
            kk = dep_phase[j]
            rate_of[j] = (float(np.atleast_1d(sn.mu[ist][r])[kk])
                          * float(np.atleast_1d(sn.phi[ist][r])[kk]))
        else:
            rate_of[j] = rates[ind, r]

    # --- Propensity functions a[j](X, bufs) ----------------------------------
    # Every share helper below is a CLASS-level law and is reused unchanged on
    # the class counts; phase expansion enters solely as the kir/nir factor,
    # which splits that class share across the class's phases exactly as
    # State.afterEventStation does.
    def make_prop(jj):
        ind, rr = fromIR[jj]
        fidx = fromIdx[jj]
        base = rate_of[jj]
        kfrac = (lambda X: _kir_frac(X, fidx, smap, ind, rr))
        if not sn.isstation[ind]:
            return lambda X, bufs, svc: (base * kfrac(X)
                                    * min(1.0, _class_pop(X, smap, ind, rr)))
        ist = int(sn.nodeToStation[ind])
        sched = _sched_of(sn, ist)

        # buffered-PH departure/phase-transition rates read the in-service multiset svc, not nvec; see _kb/06-solver-catalog.md SSA svcph section.
        if bufph_class[ind, rr]:
            kk_ph = int(phase_from[jj]) if is_phase[jj] else int(dep_phase[jj])
            def f_bufph(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * float(svc[ind][rr, kk_ph])
                        * _lldfac(ist, float(np.sum(npop))) * _cdfac(ist, npop, rr))
            return f_bufph

        # a phase-transition reaction is throttled by the same scheduling rate law as a departure (PS-family jobs advance phases only at their shared rate).
        if sched == SchedStrategy.EXT:
            # a Source's arrival rate is state-independent; applying the kir/nir share would latch it to zero once the fictitious token count crosses 0.
            return lambda X, bufs, svc: base
        if sched == SchedStrategy.INF:
            return lambda X, bufs, svc: (base * kfrac(X) * _class_pop(X, smap, ind, rr)
                                    * _cdfac(ist, _class_counts(X, smap, ind), rr))
        if sched in (SchedStrategy.PS, SchedStrategy.LPS):
            # LPS shares the PS rate law in State.afterEventStation: the
            # sharing limit is the server count, so min(ni,c) already covers it.
            if R == 1:
                def f_ps1(X, bufs, svc):
                    nir = _class_pop(X, smap, ind, rr)
                    return (base * kfrac(X) * min(mi[ind], nir) * _lldfac(ist, nir)
                            * _cdfac(ist, _class_counts(X, smap, ind), rr))
                return f_ps1
            def f_ps(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                total = epstol + float(np.sum(npop))
                return (base * kfrac(X) * (npop[rr] / total) * min(mi[ind], total)
                        * _lldfac(ist, total) * _cdfac(ist, npop, rr))
            return f_ps
        if sched == SchedStrategy.DPS:
            wrow = wnorm[ist]
            def f_dps(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * kfrac(X) * _dpsshare(wrow, npop, rr)
                        * _lldfac(ist, float(np.sum(npop))) * _cdfac(ist, npop, rr))
            return f_dps
        if sched == SchedStrategy.GPS:
            wrow = wnorm[ist]
            def f_gps(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * kfrac(X) * _gpsshare(wrow, npop, rr)
                        * _lldfac(ist, float(np.sum(npop))) * _cdfac(ist, npop, rr))
            return f_gps
        if sched in _LIST_SCHED:
            # PAS/OI class-r departure rate = summed Delta_mu over positions whose pass-and-swap ejects a class-r job; see after_event_station_pas.
            mu_fun, G = _oi_param(sn, ind)
            return lambda X, bufs, svc: _oirate(mu_fun, G, bufs[ind], rr)
        if sched in _BUFFERED_SCHED:
            def f_fcfs(X, bufs, svc):
                waiting = sum(1 for cl in bufs[ind] if cl == rr + 1)
                npop = _class_counts(X, smap, ind)
                in_service = npop[rr] - waiting
                if in_service <= 0:
                    return 0.0
                total = float(np.sum(npop))
                return (base * kfrac(X) * in_service * _lldfac(ist, total)
                        * _cdfac(ist, npop, rr))
            return f_fcfs
        if sched == SchedStrategy.POLLING:
            # A polling station has a single server that serves exactly one job,
            # of the class its controller currently attends. The class-r service
            # departure therefore fires only while the controller is SERVING
            # class r, at the plain service rate of the one job in service --
            # never scaled by the class population, since the other class-r jobs
            # wait in the buffer for the server to come back. No kir/nir share
            # is applied: service at a polling station is exponential (phase-type
            # is rejected in _build_nrm_problem), so the class is single-phase.
            def f_poll(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * _poll_serve_gate(bufs[ind], rr)
                        * _lldfac(ist, float(np.sum(npop)))
                        * _cdfac(ist, npop, rr))
            return f_poll
        if sched == SchedStrategy.PSPRIO:
            def f_psprio(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * kfrac(X) * _psprioshare(sn, npop, rr, mi[ind])
                        * _lldfac(ist, _prio_pop(sn, npop, rr, mi[ind]))
                        * _cdfac(ist, npop, rr))
            return f_psprio
        if sched == SchedStrategy.DPSPRIO:
            wrow = wnorm[ist]
            def f_dpsprio(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * kfrac(X) * _dpsprioshare(sn, wrow, npop, rr, mi[ind])
                        * _lldfac(ist, _prio_pop(sn, npop, rr, mi[ind]))
                        * _cdfac(ist, _prio_vec(sn, npop, rr, mi[ind]), rr))
            return f_dpsprio
        if sched == SchedStrategy.GPSPRIO:
            wrow = wnorm[ist]
            def f_gpsprio(X, bufs, svc):
                npop = _class_counts(X, smap, ind)
                return (base * kfrac(X) * _gpsprioshare(sn, wrow, npop, rr, mi[ind])
                        * _lldfac(ist, _prio_pop(sn, npop, rr, mi[ind]))
                        * _cdfac(ist, _prio_vec(sn, npop, rr, mi[ind]), rr))
            return f_gpsprio
        return lambda X, bufs, svc: base * kfrac(X) * _class_pop(X, smap, ind, rr)

    a = [make_prop(j) for j in range(num)]

    # --- Reneging propensities ----------------------------------------------
    # Only the jobs actually waiting can abandon, so the rate is the class-r
    # buffer occupancy, the same quantity the FCFS-family rate law relies on.
    def make_renege(j):
        ind, rr = fromIR[j]
        mu = renege_mu[j]
        return lambda X, bufs, svc: mu * sum(1 for cl in bufs[ind] if cl == rr + 1)

    # Retrial propensities: only jobs actually in orbit retry, and only a free
    # server admits them. The orbit is the buffer, and in-service is population
    # minus orbit occupancy -- the "total > mi" test the other policies use is
    # INVALID here, because a departure does not promote, so the orbit can be
    # full while servers sit idle.
    def make_retry(j):
        ind, rr = fromIR[j]
        mu = retry_mu[j]

        def f_retry(X, bufs, svc):
            orbit = sum(1 for cl in bufs[ind] if cl == rr + 1)
            if orbit <= 0:
                return 0.0
            in_service = float(np.sum(X[smap.node_slots(ind)])) - len(bufs[ind])
            return mu * orbit if in_service < mi[ind] else 0.0
        return f_retry

    # Polling switchover propensity: the total leaving rate of the current
    # switchover phase, 0 unless the controller is SWITCHING. The choice between
    # advancing to another phase and absorbing (arriving at the target buffer) is
    # resolved at firing time in the run loop, exactly as a routed departure
    # resolves its destination after it fires.
    def make_poll_sw(j):
        ind = int(poll_sw_node[j])
        pinfo = poll_info[ind]
        return lambda X, bufs, svc: _poll_sw_rate(bufs[ind], pinfo)

    for j in range(n_dep, len(fromIdx)):
        if is_poll_sw[j]:
            a.append(make_poll_sw(j))
        elif is_retry[j]:
            a.append(make_retry(j))
        else:
            a.append(make_renege(j))

    # FCR DROP destroys refused job at firing (never scales the propensity, which would keep it at source); see _kb/06-solver-catalog.md SSA FCR update.
    fcr = _Fcr(sn)

    # --- Propensity dependencies D[k] ----------------------------------------
    D: List[List[int]] = [list() for _ in range(S.shape[1])]
    for kk in range(S.shape[1]):
        if is_retry[kk]:
            # a retry has an all-zero stoichiometry column, so its dependency set (every reaction at the affected node) is supplied explicitly, not derived.
            node_k = fromIR[kk][0]
            D[kk] = [j for j in range(len(fromIdx))
                     if int(smap.node[fromIdx[j]]) == node_k]
            continue
        J = [i for i in range(S.shape[0]) if S[i, kk] != 0.0]
        vecd = []
        for pos in J:
            # affected slots decoded through the phase-expansion slot map (never arithmetically), collecting every phase-slot of each affected node.
            ind = int(smap.node[pos])
            sl = smap.node_slots(ind)
            vecd.extend(range(sl.start, sl.stop))
        if vecd:
            vecd_unique = list(dict.fromkeys(vecd))
            vecs = []
            seen = set()
            for u in vecd_unique:
                for kk2 in range(S.shape[1]):
                    # no fcr.on propensity widening: regions no longer gate rates (see the FCR note above); admission resolves at firing time on the drawn destination.
                    touches = S[u, kk2] < 0.0
                    if touches and kk2 not in seen:
                        seen.add(kk2)
                        vecs.append(kk2)
            D[kk] = vecs

    # retry's all-zero stoichiometry column excludes it from sign-based dependency derivation, so it must be refreshed by hand whenever its node changes.
    for j in np.flatnonzero(is_retry):
        indj = fromIR[j][0]
        slots = smap.node_slots(indj)
        for kk in range(S.shape[1]):
            if np.any(S[slots, kk] != 0.0) or fromIR[kk][0] == indj:
                if j not in D[kk]:
                    D[kk].append(int(j))

    # Remove self-loop (-inf) markings now that D accounts for them
    S[np.isinf(S)] = 0.0

    return (S, D, a, fromIdx, fromIR, nvec0, buffers0, mi, fcr, _Balk(sn),
            is_renege, _Sig(sn), is_retry, _Rr(sn, sn.state), smap, n_dep_only,
            is_phase, is_poll, poll_info, is_poll_sw, poll_sw_node,
            svcph0, bufph_node, is_buf_svc, dep_phase, phase_from, phase_to,
            is_cache_rx, cache_hit_slot, cache_miss_slot, is_cache_node, is_cache_read,
            cache_retr_dest)


def _build_routing(S):
    """Per-reaction routing for inverse-CDF destination sampling.

    Mirrors MATLAB next_reaction_method_direct: P = S with negative entries
    incremented by 1, so each firing moves exactly one job to a single
    stochastically chosen destination (keeping the marginal state integer).
    Without this a fractional routing column would be applied in full, draining
    immediate pass-through nodes (e.g. ClassSwitch) below zero and biasing
    station queue lengths.
    """
    num_reactions = S.shape[1]
    rows = S.shape[0]
    dest_row = [None] * num_reactions
    cdf = [None] * num_reactions
    nnzP = [0] * num_reactions
    for k in range(num_reactions):
        dest = []
        pr = []
        for row in range(rows):
            v = S[row, k]
            p = v + 1.0 if v < 0.0 else v  # P = S; P(P<0) += 1
            if p > 0.0:
                dest.append(row)
                pr.append(p)
        nnzP[k] = len(dest)
        dest_row[k] = np.asarray(dest, dtype=int)
        cdf[k] = np.cumsum(pr) if pr else np.zeros(0)
    return nnzP, dest_row, cdf


def _sq_param(sn, ind, r):
    """d of a SQ-routed (node, class), from sn.nodeparam."""
    np_ = getattr(sn, 'nodeparam', None)
    if not np_ or ind not in np_ or not isinstance(np_[ind], dict):
        return 2
    entry = np_[ind].get(r)
    if not isinstance(entry, dict):
        return 2
    k = entry.get('d', 2)     # sub_sq default when nodeparam carries no d
    return int(k) if k else 2


def _build_sq_k(sn, fromIR, routing):
    """
    Number of candidates each SQ-routed reaction draws, 0 when it does
    not route with SQ.

    Power-of-k choices samples k candidates uniformly WITH replacement and joins
    the one holding the smallest total population, ties broken by first
    occurrence in the sampled tuple. This is the sampled form of the marginal
    enumerated by sub_sq in MNetwork.refreshRoutingMatrix and of LDES's
    selectSQDestination; drawing directly is equivalent for a
    simulator and avoids enumerating the ndest^d tuples. The m>0 variant
    forces the previous pick as the last candidate, which needs a
    per-(node,class) memory the reaction network does not carry, so those models
    are routed to the serial engine and never reach here.
    """
    from ....constants import RoutingStrategy
    nnzP, dest_row, _ = routing
    kch_val = int(RoutingStrategy.SQ.value)
    out = [0] * len(nnzP)
    if getattr(sn, 'routing', None) is None:
        return out
    for k in range(len(nnzP)):
        if nnzP[k] <= 1:
            continue
        ind, r = fromIR[k]
        v = sn.routing[ind, r]
        v = int(v.value) if hasattr(v, 'value') else int(v)
        if v != kch_val:
            continue
        kval = _sq_param(sn, ind, r)
        out[k] = max(1, min(kval, len(dest_row[k])))
    return out


def _build_jsq_flags(sn, fromIR, routing):
    """Flag reactions whose source class routes with JSQ.

    Such reactions select the destination with the smallest target-node
    population at firing time instead of inverse-CDF sampling.
    """
    from ....constants import RoutingStrategy
    nnzP, _, _ = routing
    jsq_val = int(RoutingStrategy.JSQ.value)
    flags = [False] * len(nnzP)
    if getattr(sn, 'routing', None) is None:
        return flags
    for k in range(len(nnzP)):
        if nnzP[k] > 1:
            ind, r = fromIR[k]
            v = sn.routing[ind, r]
            v = int(v.value) if hasattr(v, 'value') else int(v)
            if v == jsq_val:
                flags[k] = True
    return flags


def _fire_reaction(kfire, nvec, S, routing, src_row, jsq_flags=None, R=1,
                   fcr=None, fromIR=None, sq_k=None, balk=None,
                   sig=None, buffers=None, mi=None, rr=None, smap=None,
                   fcr_buf=None, sn=None, is_phase=None, block=None):
    """Apply one firing; sample a single destination when there are several.

    JSQ-routed reactions join the candidate whose destination node holds the
    smallest total population (each candidate evaluated on its own queue,
    never the routing node's; ties split uniformly). All other reactions use
    inverse-CDF sampling over the static routing probabilities.

    A finite capacity region does NOT filter the routing draw: routing picks
    the destination first and the region decides admission at the destination's
    entry afterwards, dropping the job on refusal.

    Returns the destination state-row index, -1 for self-loop / no move (the
    source departs either way), or _BLOCKED when the firing is cancelled because
    a closed-class job found no room and may not be dropped -- see _Block.
    """
    nnzP, dest_row, cdf = routing
    if nnzP[kfire] > 1:
        cand = dest_row[kfire]
        if jsq_flags is not None and jsq_flags[kfire]:
            npop = np.full(len(cand), np.inf)
            for x in range(len(cand)):
                jnd = int(smap.node[int(cand[x])])
                npop[x] = float(np.sum(nvec[smap.node_slots(jnd)]))
            amins = np.flatnonzero(npop == npop.min())
            sel = int(amins[int(np.random.random() * len(amins))]) if len(amins) > 1 else int(amins[0])
        elif rr is not None and rr.on and (fromIR[kfire] in rr.isrr):
            # round-robin: advance the pointer, then take the destination it lands on.
            src_node, src_class = fromIR[kfire]
            jnd = _rr_next(rr, src_node, src_class)
            # a phase-type destination draws its entry phase from pentry among the pointer-fixed node's candidates (RUN-10: fixing phase 0 biases service time).
            cd = cdf[kfire]
            matches = [x for x in range(len(cand))
                       if int(smap.node[int(cand[x])]) == jnd]
            if not matches:
                raise ValueError(
                    'Round-robin selected node %d, which is not a routing '
                    'destination of node %d.' % (jnd, src_node))
            if len(matches) == 1:
                sel = matches[0]
            else:
                w = np.array([cd[x] - (cd[x - 1] if x > 0 else 0.0)
                              for x in matches], dtype=float)
                tot = float(w.sum())
                if tot <= 0.0:
                    sel = matches[0]
                else:
                    u = np.random.random() * tot
                    acc = 0.0
                    sel = matches[-1]
                    for i, x in enumerate(matches):
                        acc += w[i]
                        if acc > u:
                            sel = x
                            break
        elif sq_k is not None and sq_k[kfire] > 0:
            # SQ (k-choices): draw k candidates uniformly with replacement, keep the least loaded, ties broken by first occurrence.
            npop = np.empty(len(cand))
            for x in range(len(cand)):
                jnd = int(smap.node[int(cand[x])])
                npop[x] = float(np.sum(nvec[smap.node_slots(jnd)]))
            sel = 0
            best = np.inf
            draws = min(sq_k[kfire], len(cand))
            for _t in range(draws):
                x = int(np.random.random() * len(cand))
                if npop[x] < best:
                    best = npop[x]
                    sel = x
        else:
            u = np.random.random()
            cd = cdf[kfire]
            sel = len(cd) - 1
            for x in range(len(cd)):
                if cd[x] > u:
                    sel = x
                    break
        # balking is decided on the pre-arrival population; a balked job is lost (source still releases it).
        dest = int(dest_row[kfire][sel])
        # A closed job that finds no room BLOCKS: the firing is cancelled before
        # any gate that would consume it, because a job that cannot leave its
        # station never gets the chance to balk or to be dropped.
        if block is not None and block.is_blocked(nvec, dest, src_row, R, smap):
            block.last_dest = dest
            return _BLOCKED
        lost = balk is not None and balk.on and _balk_draw(balk, nvec, dest, R, smap)
        # an open arrival at a full physically-capped destination is lost like a balk; mirrors State.afterEventStation's finite-capacity gate.
        if not lost and _capacity_loss(sn, nvec, dest, R, smap):
            lost = True
        # region refusal uses the pre-arrival population: DROP loses the job, WAITQ parks it head-of-line in the region FIFO; the source departs either way.
        if not lost and fcr is not None and fcr.on:
            dst_n = int(smap.node[dest])
            dst_c = int(smap.cls[dest])
            fref = _fcr_refusing_region(fcr, nvec, fromIR[kfire][0], fromIR[kfire][1], dst_n, dst_c, R, smap)
            if fref >= 0:
                lost = True
                if fcr_buf is not None and fcr.waitq[fref, dst_c]:
                    fcr_buf[fref].append(dst_n * R + dst_c)
        if lost:
            nvec[src_row] -= 1.0
            return -1
        if sig is not None and sig.on and _sig_is_signal_arrival(sig, dest, R, smap):
            # the signal is annihilated on arrival: it never joins the station
            nvec[src_row] -= 1.0
            _sig_apply(sig, nvec, buffers, dest, R, mi, smap)
            return -1
        nvec[src_row] -= 1.0
        nvec[dest] += 1.0
        return dest
    if nnzP[kfire] == 1:
        dest = int(dest_row[kfire][0])
        # A PHASE change is not an arrival -- its destination is another phase
        # slot of the SAME job at the SAME station -- so none of the arrival-side
        # gates below may see it. Balking and the capacity gate both LOSE the job
        # when they do; the region gate is inert on a phase change
        # (_fcr_refusing_region discounts the source in the same region, so
        # src==dst cancels and it can never refuse -- measured at 0 refusals in
        # 49998 consultations), and is excluded here to state that invariant
        # rather than to fix a defect. What makes the other two bite HERE and not
        # in the multi-destination branch is the ORDER: there the gates run
        # BEFORE the source decrement and see a true pre-arrival population,
        # while here they run before the update below, so the firing job is
        # still counted at its own station and a phase change at exactly cap
        # reads cap >= cap.
        phase_fire = is_phase is not None and is_phase[kfire]
        # Same closed-class block as above; a phase change is not an arrival.
        if (not phase_fire and block is not None
                and block.is_blocked(nvec, dest, src_row, R, smap)):
            block.last_dest = dest
            return _BLOCKED
        lost = (not phase_fire and balk is not None and balk.on
                and _balk_draw(balk, nvec, dest, R, smap))
        # An open arrival at a full physically-capped destination is lost, as a
        # balked one is (renege/retry carry no destination and never reach here).
        if not lost and not phase_fire and _capacity_loss(sn, nvec, dest, R, smap):
            lost = True
        # region gate applies to single-destination departures too; renege/retry columns have no destination and never reach this check.
        if not lost and not phase_fire and fcr is not None and fcr.on:
            dst_n = int(smap.node[dest])
            dst_c = int(smap.cls[dest])
            fref = _fcr_refusing_region(fcr, nvec, fromIR[kfire][0], fromIR[kfire][1], dst_n, dst_c, R, smap)
            if fref >= 0:
                lost = True
                if fcr_buf is not None and fcr.waitq[fref, dst_c]:
                    fcr_buf[fref].append(dst_n * R + dst_c)
        if lost:
            nvec[src_row] -= 1.0
            return -1
        if sig is not None and sig.on and _sig_is_signal_arrival(sig, dest, R, smap):
            nvec[src_row] -= 1.0
            _sig_apply(sig, nvec, buffers, dest, R, mi, smap)
            return -1
        nvec += S[:, kfire]
        return dest
    nvec += S[:, kfire]
    return -1


def _draw_entry_phase(sn, jnd, s, nphjs):
    """Sample the service phase a class-s job starts in at node jnd from its
    entry distribution pie. A single-phase class always enters phase 0."""
    if nphjs <= 1:
        return 0
    return _draw_from_dist(_entry_probs(sn, jnd, s, nphjs))


def _update_buffers(kfire, nvec, buffers, fromIR, destPos, mi, R, sn, smap: _Smap,
                    svcph=None, bufph_node=None, is_buf_svc=None, dep_phase=None,
                    start_count=None, preempt_count=None, no_promote=False,
                    arrival_in_service=False):
    """Maintain the ordered per-node buffers after reaction kfire fires. At a
    buffered-PH node the same events also move jobs in and out of the in-service
    phase multiset svcph; the returned flag says whether svcph changed so the
    caller forces a full propensity refresh (svcph is not in the stoichiometry,
    so the static dependency set misses it)."""
    ind = fromIR[kfire][0]
    svc_changed = False

    # buffered-PH departure drops the completing job's in-service phase (dep_phase); promotion refills the freed server at a fresh entry phase.
    if bufph_node is not None and bufph_node[ind] and is_buf_svc is not None and is_buf_svc[kfire]:
        r = fromIR[kfire][1]
        svcph[ind][r, int(dep_phase[kfire])] -= 1.0
        svc_changed = True

    # Immediate feedback (sn.immfeed, State.immfeedSyncMask): a departure routed
    # straight back to its own buffered station, in a class the station holds
    # its server for, keeps the server. The vacated server is NOT given to a
    # waiting job and the fed-back job seizes it again at once, as
    # after_event does under no_promote: the buffer is untouched and the
    # fed-back job starts a fresh service (a START, and a fresh entry phase at a
    # buffered-PH node).
    if _is_immfeed_self_loop(ind, destPos, sn, smap) and _is_buffered(ind, sn):
        s = int(smap.cls[destPos])
        if start_count is not None:
            start_count[ind, s] += 1.0
        if bufph_node is not None and bufph_node[ind]:
            ke = _draw_entry_phase(sn, ind, s, int(smap.nph[ind, s]))
            svcph[ind][s, ke] += 1.0
            svc_changed = True
        return svc_changed

    # an order-independent departure is a pass-and-swap rewrite (chain shift + slot removal), not a promotion.
    if _is_list_sched(ind, sn) and buffers[ind]:
        old_list = list(buffers[ind])
        buffers[ind] = _oi_depart(sn, ind, buffers[ind], fromIR[kfire][1])
        # An order-independent station serves every position whose rate
        # increment Delta_mu is positive, so a departure starts whichever
        # positions cross from a zero increment to a positive one -- the same
        # rule State.afterEventStationPAS tags.
        _add_oi_started(sn, ind, old_list, list(buffers[ind]), R, start_count)
        # No early return: the arrival half below must still run, so a PAS
        # departure routed to a buffered station joins that station's buffer.
        # The promotion block is skipped because _is_buffered is False here.

    # departure from a buffered station promotes the discipline's chosen job; except a retrial station (orbit re-enters only via RETRY, not on departure).
    # A synchronous call (no_promote, _Rep) keeps the vacated server for its REPLY.
    if (_is_buffered(ind, sn) and buffers[ind] and not no_promote
            and not _is_retrial_station(ind, sn)):
        pos = _pick_from_buffer(buffers[ind], sn, int(sn.nodeToStation[ind]))
        promoted = int(buffers[ind][pos])   # class id (1-based)
        del buffers[ind][pos]
        if start_count is not None and 0 < promoted <= R:
            start_count[ind, promoted - 1] += 1.0  # takes the freed server
        if bufph_node is not None and bufph_node[ind]:
            # The promoted waiting job starts service now, entering a phase drawn
            # from its entry distribution pie (the same allocation the init uses).
            ke = _draw_entry_phase(sn, ind, promoted - 1, int(smap.nph[ind, promoted - 1]))
            svcph[ind][promoted - 1, ke] += 1.0
            svc_changed = True

    # Destination is the (state-row) position selected by the routing draw
    if destPos < 0:
        return svc_changed
    if arrival_in_service:
        # A REPLY that releases its caller's held server takes that server at once
        # (_Rep): a service start, never a place in the buffer.
        jnd_a, s_a = int(smap.node[destPos]), int(smap.cls[destPos])
        if start_count is not None:
            start_count[jnd_a, s_a] += 1.0
        if bufph_node is not None and bufph_node[jnd_a]:
            ke = _draw_entry_phase(sn, jnd_a, s_a, int(smap.nph[jnd_a, s_a]))
            svcph[jnd_a][s_a, ke] += 1.0
            svc_changed = True
        return svc_changed
    arr_changed = _apply_arrival_buffer(int(smap.node[destPos]), int(smap.cls[destPos]),
                                        nvec, buffers, mi, R, sn, smap, svcph, bufph_node,
                                        start_count, preempt_count)
    return svc_changed or arr_changed


def _add_oi_started(sn, ind, cold, cnew, R, start_count):
    """Add the START counts of a pass-and-swap rewrite: the positions of CNEW
    that are served (Delta_mu > 0) and were not served in COLD."""
    if start_count is None:
        return
    np_ = sn.nodeparam[ind] if sn.nodeparam is not None and ind in sn.nodeparam else None
    mu_fun = None
    if np_ is not None:
        mu_fun = np_.get('svcRateFun', None) if isinstance(np_, dict) else getattr(np_, 'svcRateFun', None)
    if mu_fun is None:
        return
    inc_new = _oi_increments(mu_fun, cnew)
    inc_old = _oi_increments(mu_fun, cold)
    for p in range(len(inc_new)):
        if inc_new[p] <= 0:
            continue
        if p < len(inc_old) and inc_old[p] > 0:
            continue
        cls = int(cnew[p]) - 1
        if 0 <= cls < R:
            start_count[ind, cls] += 1.0


def _oi_increments(mu_fun, c):
    """Per-position increments Delta_mu(c1..cp) = mu(c1..cp) - mu(c1..c_{p-1})."""
    inc = []
    mu_prev = 0.0
    for p in range(len(c)):
        prefix = np.asarray([int(x) - 1 for x in c[:p + 1]], dtype=float).reshape(1, -1)
        mu_cur = float(mu_fun(prefix))
        inc.append(mu_cur - mu_prev)
        mu_prev = mu_cur
    return inc


def _is_immfeed_self_loop(ind, dest_pos, sn, smap: _Smap) -> bool:
    """True when the firing at node ``ind`` routes its job back to ``ind`` in a
    class the station holds its server for (``sn.immfeed``). The class read is
    the destination one, as ``State.immfeedSyncMask`` reads the passive class."""
    if dest_pos is None or dest_pos < 0 or not sn.isstation[ind]:
        return False
    immfeed = getattr(sn, 'immfeed', None)
    if immfeed is None:
        return False
    immfeed = np.asarray(immfeed)
    if immfeed.size == 0 or int(smap.node[dest_pos]) != ind:
        return False
    ist = int(sn.nodeToStation[ind])
    s = int(smap.cls[dest_pos])
    if immfeed.ndim != 2 or not (0 <= ist < immfeed.shape[0] and 0 <= s < immfeed.shape[1]):
        return False
    return bool(immfeed[ist, s])


def _immfeed_route_row(sn, rtnodes, ind, r, R, I):
    """Routing row of departures of class r at node ``ind``.

    At a station with an immediate-feedback class the ClassSwitch nodes that
    link() inserts for a class-switching self-loop are FOLDED into the row, as
    refreshSync folds them into sn.rt for the serial engine: a ClassSwitch is a
    zero-time pass-through, so the fold leaves the routing law unchanged and lets
    the departure land directly on (ind, s), where _update_buffers recognises the
    self-loop. Every other node's row is sn.rtnodes unchanged.
    """
    row = np.asarray(rtnodes[ind * R + r, :], dtype=float)
    immfeed = getattr(sn, 'immfeed', None)
    if not sn.isstation[ind] or immfeed is None or np.asarray(immfeed).size == 0:
        return row
    ist = int(sn.nodeToStation[ind])
    imf = np.asarray(immfeed)
    if imf.ndim != 2 or ist >= imf.shape[0] or not np.any(imf[ist, :]):
        return row
    row = row.copy()
    for _ in range(I):
        moved = False
        for jnd in range(I):
            if sn.nodetype[jnd] != NodeType.CLASSSWITCH:
                continue
            for c in range(R):
                w = row[jnd * R + c]
                if w <= 0.0:
                    continue
                row[jnd * R + c] = 0.0
                row = row + w * np.asarray(rtnodes[jnd * R + c, :], dtype=float)
                moved = True
        if not moved:
            break
    return row


def _apply_arrival_buffer(jnd, r, nvec, buffers, mi, R, sn, smap: _Smap,
                          svcph=None, bufph_node=None,
                          start_count=None, preempt_count=None):
    """Join a just-arrived class-r job to the ordered buffer of destination node
    jnd, if that node is buffered. nvec already includes the arrival. Shared by
    :func:`_update_buffers` (routed arrivals) and :func:`_fcr_release_cascade`
    (WAITQ releases), so the two paths cannot drift. Mirrors MATLAB
    applyArrivalBuffer. At a buffered-PH destination a job that enters service
    (rather than waiting) is added to svcph at a pie-drawn entry phase; the
    returned flag says whether svcph changed."""
    if _is_list_sched(jnd, sn):
        # PAS/OI arrival joins the back of the ordered list; capacity is the station's own cap, not a server/buffer split.
        if len(buffers[jnd]) < sn.cap[int(sn.nodeToStation[jnd])]:
            old_list = list(buffers[jnd])
            buffers[jnd].append(r + 1)      # newest last
            _add_oi_started(sn, jnd, old_list, list(buffers[jnd]), R, start_count)
        return False

    # Arrival at a buffered destination node
    if _is_buffered(jnd, sn):
        total_at_dest = float(np.sum(nvec[smap.node_slots(jnd)]))
        entered_service = False
        if _is_retrial_station(jnd, sn):
            # a retrial station breaks the usual buffer invariant (orbit may be occupied while servers idle), so an arrival must check the servers directly.
            in_svc = (total_at_dest - 1) - len(buffers[jnd])
            if in_svc >= mi[jnd]:
                buffers[jnd].appendleft(r + 1)
            else:
                entered_service = True
        elif total_at_dest > mi[jnd]:
            if _is_preemptive(jnd, sn):
                # preempt-resume arrival seizes a server; the displaced incumbent joins the buffer, leaving the new job in service.
                c = _pick_preempted(nvec, buffers[jnd], jnd, r, R, smap)
                if c > 0:
                    buffers[jnd].appendleft(c)   # addFirst
                    if preempt_count is not None and c <= R:
                        preempt_count[jnd, c - 1] += 1.0  # displaced incumbent
                entered_service = True
            else:
                # All servers busy - arriving job joins back of buffer
                buffers[jnd].appendleft(r + 1)   # addFirst
        else:
            # A server is free: the job goes straight into service.
            entered_service = True
        if entered_service and start_count is not None:
            start_count[jnd, r] += 1.0  # the arrival took a server
        if entered_service and bufph_node is not None and bufph_node[jnd]:
            ke = _draw_entry_phase(sn, jnd, r, int(smap.nph[jnd, r]))
            svcph[jnd][r, ke] += 1.0
            return True
    return False


# =============================================================================
# Direct method: Gibson & Bruck NRM with indexed min-heap
# =============================================================================
def _nrm_warmup(options, samples) -> int:
    """Firings whose tallies are discarded: floor(warmupfrac*samples).

    ``options.warmupfrac`` is resolved by :func:`ssa_warmupfrac` in the SSA
    dispatcher; an unset value reads as 0 here.
    """
    wf = getattr(options, 'warmupfrac', None)
    if wf is None:
        return 0
    wf = min(max(float(wf), 0.0), 0.99)
    return int(wf * samples)  # floor, wf*samples >= 0


def solver_ssa_nrm(sn, options: Optional[SolverSSAOptions] = None) -> SolverSSAReturn:
    """Steady-state analysis via the Next-Reaction Method with direct metrics."""
    if options is None:
        options = SolverSSAOptions()
    if options.seed and options.seed > 0:
        np.random.seed(options.seed)

    # Immediate feedback (sn.immfeed) is modeled: a fed-back job keeps its
    # server (_update_buffers, _is_immfeed_self_loop), as in the serial engine.

    samples = options.samples
    # mu/phi/pie/phasessz/phaseshift/phases and sn.proc rewrites are snapshotted and restored so nothing leaks into a later solver sharing this sn.
    import copy as _copy
    _orig = {f: _copy.deepcopy(getattr(sn, f))
             for f in ('mu', 'phi', 'pie', 'proc', 'phasessz', 'phaseshift',
                       'phases')}
    try:
        with _timeutil.arm(_timeutil.budget_of(options)) as _tscope:
            ret = _solver_ssa_nrm_run(sn, options, samples)
        if _tscope.tripped:
            ret.timedOut = True
        return ret
    finally:
        for f, v in _orig.items():
            setattr(sn, f, v)


def _nrm_normalize(QN, UN, TN, total_time, sn, servers, rate_util=None):
    """Normalize the running integrals into the point estimates QN, UN, TN.

    QN and UN are time integrals and TN the departure-rate integral NET of the blocked firings,
    all over a span of length ``total_time``. Shared by the point estimate and by every batch of
    the confidence interval (MATLAB nrmNormalize). Returns new arrays.
    """
    M = sn.nstations
    K = sn.nclasses
    QN = QN.copy()
    UN = UN.copy()
    TN = TN.copy()
    if total_time > 0:
        QN /= total_time
        UN /= total_time
        TN /= total_time

    # class-dependent stations report utilization as T*S/peak against the declared per-class peak rate, matching the analytic solvers and serial SSA.
    cd_cell = getattr(sn, 'cdscaling', None)
    cd_peak = getattr(sn, 'cdscalingpeak', None)
    jd_cell = getattr(sn, 'jdscaling', None)
    jd_peak = getattr(sn, 'jdscalingpeak', None)
    if (cd_cell is not None and cd_peak is not None) or (jd_cell is not None and jd_peak is not None):
        for ist in range(M):
            has_cd = cd_cell is not None and ist < len(cd_cell) and cd_cell[ist] is not None
            has_jd = jd_cell is not None and ist < len(jd_cell) and jd_cell[ist] is not None
            if not (has_cd or has_jd):
                continue
            for kk in range(K):
                rate = sn.rates[ist, kk]
                # effective peak = product of declared cd and jd peaks (missing = 1)
                peak = 1.0
                if has_cd:
                    peak *= cd_peak[ist, kk]
                if has_jd:
                    peak *= jd_peak[ist, kk]
                if np.isfinite(rate) and rate > 0 and np.isfinite(peak) and peak > 0:
                    UN[ist, kk] = TN[ist, kk] / rate / peak
                else:
                    UN[ist, kk] = 0.0

    # Load-dependent stations report the same work-based utilization, T*S/peak
    # against peak = max(c, max(alpha)). The accumulator above integrates BUSY
    # TIME, which is a different quantity once alpha(n) != 1: a server running
    # alpha(n) times faster does the same work in less time, so busy time reads
    # it as no busier than one at its nominal rate. That put NRM at 0.9587 on a
    # 4-job closed model with alpha = [1 1.5 2 2.5] where CTMC, MVA, NC and
    # serial SSA all report 0.6612 -- and left the two SSA engines disagreeing
    # with each other. INF keeps U = Q, as everywhere else.
    _lld_all = getattr(sn, 'lldscaling', None)
    if _lld_all is not None:
        _lld_all = np.atleast_2d(np.asarray(_lld_all, dtype=float))
        for ist in range(M):
            if ist >= _lld_all.shape[0] or _lld_all.shape[1] == 0:
                continue
            _row = _lld_all[ist, :]
            if np.allclose(_row, 1.0):
                continue
            if _sched_of(sn, ist) in (SchedStrategy.INF, SchedStrategy.EXT):
                continue
            peak = max(float(servers[ist]), float(np.max(_row)))
            for kk in range(K):
                rate = sn.rates[ist, kk]
                if np.isfinite(rate) and rate > 0 and peak > 0:
                    UN[ist, kk] = TN[ist, kk] / rate / peak
                else:
                    UN[ist, kk] = 0.0

    # A station whose departures a full destination can refuse reports the rate
    # form T/mu/c (rate_util, see _blocking_sources), as the serial analyzer does.
    if rate_util is not None:
        for ist, kk in zip(*np.nonzero(rate_util)):
            rate = sn.rates[ist, kk]
            c = float(servers[ist])
            if np.isfinite(rate) and rate > 0 and np.isfinite(c) and c > 0:
                UN[ist, kk] = TN[ist, kk] / rate / c

    return QN, UN, TN


def _nrm_batch_init(samples, n_warm, M, K):
    """Snapshot schedule of the batch means: ssa_batch_count() batches of equal firing count over
    the post-warmup path, or none below 10 firings a batch (MATLAB nrmBatchInit)."""
    from .batch_ci import ssa_batch_count, MIN_BATCH_EVENTS
    B = ssa_batch_count()
    every = (samples - n_warm) // B
    return {'B': B, 'every': every, 'on': every >= MIN_BATCH_EVENTS, 'k': 0,
            'Q': np.zeros((B, M, K)), 'U': np.zeros((B, M, K)), 'T': np.zeros((B, M, K)),
            'H': np.zeros((B, M, K)), 't': np.zeros(B)}


def _nrm_batch_stats(bm, sn, servers, rate_util=None):
    """Per-batch Q/U/T/R (B x M x K) from the snapshots, or None when fewer than two batches
    closed (a short path or a wall-clock stop). Each batch is the difference of two snapshots
    and goes through the SAME normalization as the point estimate (MATLAB nrmBatchStats)."""
    if bm is None or not bm['on'] or bm['k'] < 2:
        return None
    M = sn.nstations
    K = sn.nclasses
    B = bm['k']
    out = {k: np.zeros((B, M, K)) for k in ('Q', 'U', 'T', 'R')}
    pQ = np.zeros((M, K)); pU = np.zeros((M, K)); pT = np.zeros((M, K)); pH = np.zeros((M, K)); pt = 0.0
    for b in range(B):
        Qb, Ub, Tb = _nrm_normalize(bm['Q'][b] - pQ, bm['U'][b] - pU, bm['T'][b] - pT,
                                    bm['t'][b] - pt, sn, servers, rate_util)
        # servers held for a REPLY are in QLen but not in RespT (_Rep)
        dtb = bm['t'][b] - pt
        Hb = (bm['H'][b] - pH) / dtb if dtb > 0 else np.zeros((M, K))
        Rb = np.zeros((M, K))
        pos = Tb > 0
        Rb[pos] = (Qb[pos] - Hb[pos]) / Tb[pos]
        out['Q'][b], out['U'][b], out['T'][b], out['R'][b] = Qb, Ub, Tb, Rb
        pQ, pU, pT, pH, pt = bm['Q'][b], bm['U'][b], bm['T'][b], bm['H'][b], bm['t'][b]
    return out


def _solver_ssa_nrm_run(sn, options, samples) -> SolverSSAReturn:
    """Body of :func:`solver_ssa_nrm`, run with sn's phase fields populated."""
    # a model with Transition nodes is an SPN, not a queueing network, routed to the SPN runner (shares NRM clocks, own firing/vanishing-marking logic).
    for ind in range(sn.nnodes):
        if sn.nodetype[ind] == NodeType.TRANSITION:
            return _solver_ssa_nrm_spn(sn, options, samples)

    (S, D, a, fromIdx, fromIR, nvec0, buffers0, mi, fcr, balk, is_renege, sig,
     is_retry, rr, smap, n_dep_only, is_phase, is_poll, poll_info, is_poll_sw,
     poll_sw_node, svcph0, bufph_node, is_buf_svc, dep_phase, phase_from,
     phase_to, is_cache_rx, cache_hit_slot, cache_miss_slot, is_cache_node,
     is_cache_read, cache_retr_dest) = _build_nrm_problem(sn)

    M = sn.nstations
    K = sn.nclasses
    R = sn.nclasses
    NK = np.asarray(sn.njobs).flatten()
    _isslc = np.asarray(sn.isslc).flatten() if sn.isslc is not None else np.zeros(R)

    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    TN = np.zeros((M, K))
    CN = np.zeros(K)
    XN = np.zeros(K)

    nvec = nvec0.copy()
    buffers = [deque(b) for b in buffers0]
    # Working copy of the in-service phase multiset (buffered-PH nodes only).
    svcph = [(arr.copy() if arr is not None else None) for arr in svcph0]
    # each polling controller is seeded to the first tangible state reachable from a canonical position; mirrors State.pollingInit / MATLAB NRM seed.
    poll_on = bool(np.any(is_poll))
    if poll_on:
        for ind in range(sn.nnodes):
            if not is_poll[ind]:
                continue
            pinfo = poll_info[ind]
            nbuf = _class_counts(nvec, smap, ind)
            q0, mode0, budget0 = polling_next(pinfo, 0, nbuf, R, arrived=True)
            buffers[ind] = _poll_land_ctrl(pinfo, q0, mode0, budget0)
    # Per-region WAITQ FIFO of parked (dst_node, dst_class) tokens, encoded as
    # dst_node*R + dst_class. Empty and untouched unless a region uses WAITQ.
    fcr_buf = [deque() for _ in range(fcr.F)] if fcr.on else []
    # Closed-class destination blocking; inert (on == False) unless some station
    # carries a cap a closed class can actually reach. See _Block.
    block = _Block(sn, R)
    # True-BAS held jobs (BUG-110): held-job counters, the free-share factor on the
    # departures of a blocking station, and the transfer cascade. See _Bas.
    bas = _Bas(sn, R)
    if bas.on:
        def _bas_wrap(f, ind_, r_):
            return lambda X, bufs, svc: f(X, bufs, svc) * bas.free_share(ind_, r_, X, bufs, smap)
        for _j in range(n_dep_only):
            if fromIR[_j][0] in bas.held and not is_phase[_j]:
                a[_j] = _bas_wrap(a[_j], fromIR[_j][0], fromIR[_j][1])
    # transfers of held jobs: departures of the blocking station that no reaction fired
    xfer_count = np.zeros((sn.nnodes, R))
    # Servers held for a pending REPLY (synchronous call), see _Rep. The effective
    # server count mi[ind] drops by the servers held there; mi is the array every
    # propensity closure and buffer test reads, so it is updated in place.
    rep = _Rep(sn, R)
    reply_int = np.zeros((M, K))   # held-server time integral, kept out of RespT
    servers = np.asarray(sn.nservers).flatten()
    # Same normalized weights the propensities use, so the PS-family
    # utilization accumulator applies identical sharing factors.
    wnorm = _build_sched_weights(sn, R)
    # Per (cache node, read class) hit/miss event counts, used to reconstruct the
    # measured hit probability (State.afterEventCache convention).
    cache_prod = np.zeros((sn.nnodes, R))   # per (cache node, PRODUCED class) count
    cache_dly = np.zeros((sn.nnodes, R))    # per (cache node, READ class) delayed hits
    # Time integral of block B of every retrieval cache, per (cache node, READ
    # class): the requests merged onto an in-flight fetch, the d_k term of the
    # retrieval-system expected latency. Block B trails the cache local state
    # (cache_retrieval_class_map orders its columns); pure bookkeeping, no draw.
    cache_bint = np.zeros((sn.nnodes, R))
    cache_b_nodes = []                       # (cache node, rc_orig_class list)
    for _cind in range(sn.nnodes):
        if is_cache_node[_cind]:
            _rsc = _np_get(sn.nodeparam[_cind], 'retrieval_system_capacity', 0)
            if _rsc is not None and np.any(np.atleast_1d(np.asarray(_rsc, dtype=float)) > 0):
                from ...state.ctmc_ssg import cache_retrieval_class_map
                _rc_orig = [int(x) for x in cache_retrieval_class_map(sn, _cind)[2]]
                if _rc_orig:
                    cache_b_nodes.append((_cind, _rc_orig))

    numReactions = S.shape[1]
    Ak = np.array([a[i](nvec, buffers, svcph) for i in range(numReactions)])

    pq = IndexedMinHeap(numReactions)
    for kk in range(numReactions):
        pq.key[kk] = (-np.log(np.random.random()) / Ak[kk]) if Ak[kk] > 0.0 else float('inf')
    pq.build_heap()

    routing = _build_routing(S)
    jsq_flags = _build_jsq_flags(sn, fromIR, routing)
    sq_k = _build_sq_k(sn, fromIR, routing)
    # Stations whose departures a full destination can refuse (BAS held, or a
    # disabled BBS/RSRD/closed departure): their Util takes the rate form T/mu/c of
    # the serial analyzer, since the busy-time integral would count a server that
    # holds a refused job as serving. INF keeps U = Q.
    rate_util = _blocking_sources(sn, block, routing, fromIR, n_dep_only, is_phase, smap, R)

    sim_time = 0.0
    total_time = 0.0
    # Derived START/PREEMPT tallies. The NRM fires one reaction at a time and
    # knows exactly which job takes a server and which is displaced, so these are
    # COUNTS of events; dividing by the simulated time at the end gives the same
    # rate the serial engine estimates from the enabled-transition rates.
    start_count = np.zeros((sn.nnodes, R))
    preempt_count = np.zeros((sn.nnodes, R))
    # Departures that were BLOCKED, per (node, class). TN above integrates the
    # PROPENSITY, which counts a departure the station never makes once its
    # successor is full (0.744 against the exact 0.652 on the BUG-81 tandem), so
    # the blocked firings are subtracted from that integral before it is
    # normalized. In expectation the count IS the integral of the blocked share
    # of the rate, so the difference is unbiased -- and unlike recomputing that
    # share it needs no second evaluation of a state-dependent dispatcher, whose
    # draw would otherwise have to be replayed.
    block_count = np.zeros((sn.nnodes, R))
    # Warmup discard (ssa_warmupfrac): the tallies restart once n_warm firings
    # have been drawn, so the initial transient enters no estimate.
    n_warm = _nrm_warmup(options, samples)
    warm_pending = n_warm > 0
    # Batch means for the confidence intervals: the running integrals are snapshotted every
    # bm['every'] firings after the warmup reset, so batch b is the difference of two snapshots
    # and goes through the SAME normalization as the point estimate (_nrm_normalize).
    from ....solvers.base import parse_confint as _parse_confint
    bm = (_nrm_batch_init(samples, n_warm, M, K)
          if _parse_confint(getattr(options, 'confint', False))[0] else None)
    if bm is not None and not bm['on']:
        bm = None
    n = 0
    from line_solver.api.io import console as _console
    _console.loop('drawing the sample path: %d samples requested', samples)
    _console_every = max(1, samples // 20)
    _wc = _WallClock(options)
    # Precompute static station metadata and per-(station, class) departure reaction lists
    _station_ind = [int(sn.stationToNode[ist]) for ist in range(M)]
    _station_sched = [_sched_of(sn, ist) for ist in range(M)]
    _is_ps_sched = [_is_ps_family(sc) for sc in _station_sched]
    _has_svc = [[_has_service(sn, ist, kk) for kk in range(K)] for ist in range(M)]
    _dep_rx_map = [
        [
            tuple(
                idx for idx in range(n_dep_only)
                if fromIR[idx][0] == _station_ind[ist]
                and fromIR[idx][1] == kk
                and not is_phase[idx]
            )
            for kk in range(K)
        ]
        for ist in range(M)
    ]
    while n < samples:
        if _wc.expired(n):
            break
        if warm_pending and n >= n_warm:
            warm_pending = False
            QN[:] = 0.0; UN[:] = 0.0; TN[:] = 0.0; total_time = 0.0
            start_count[:] = 0.0; preempt_count[:] = 0.0; block_count[:] = 0.0
            cache_prod[:] = 0.0; cache_dly[:] = 0.0; xfer_count[:] = 0.0; reply_int[:] = 0.0
            cache_bint[:] = 0.0
        if (n + 1) % _console_every == 0:
            _console.iter_line((n + 1) // _console_every,
                               'simulated %d of %d samples (%.0f%%), simulated time %.4g',
                               n + 1, samples, 100.0 * (n + 1) / samples, float(sim_time))
        kfire = pq.peek_min()
        tau_fire = pq.peek_min_key()
        if np.isinf(tau_fire):
            break  # absorbing state

        dt = tau_fire - sim_time
        total_time += dt

        for ist in range(M):
            ind = _station_ind[ist]
            sched = _station_sched[ist]
            is_ps = _is_ps_sched[ist]
            has_svc_ist = _has_svc[ist]
            dep_rx_ist = _dep_rx_map[ist]
            npop_ist = _class_counts(nvec, smap, ind) if is_ps else None
            for kk in range(K):
                # nvec counts jobs per phase now, so the class population is the
                # sum over that class's phases.
                current_pop = npop_ist[kk] if npop_ist is not None else _class_pop(nvec, smap, ind, kk)
                QN[ist, kk] += current_pop * dt

                # throughput sums the departure reactions of all a class's phases; phase-change and appended renege/retry reactions are excluded.
                dep_rate = 0.0
                for idx in dep_rx_ist[kk]:
                    dep_rate += Ak[idx]
                TN[ist, kk] += dep_rate * dt

                if sched in (SchedStrategy.INF, SchedStrategy.EXT):
                    UN[ist, kk] += current_pop * dt
                elif is_ps:
                    if has_svc_ist[kk]:
                        UN[ist, kk] += _ps_family_util(
                            sn, wnorm[ist], npop_ist, kk,
                            servers[ist], sched) * dt
                elif sched in _LIST_SCHED:
                    # PAS/OI utilization counts positions whose Delta_mu increment is positive, so a job served by several server types still counts once.
                    UN[ist, kk] += (_pas_in_svc(sn, ind, buffers[ind], kk)
                                    / servers[ist]) * dt
                elif sched == SchedStrategy.POLLING:
                    # polling class-kk utilization = fraction of time the controller is SERVING class kk.
                    ctrl = buffers[ind]
                    if len(ctrl) >= 2 and int(ctrl[0]) == 1 and int(ctrl[1]) == kk:
                        UN[ist, kk] += dt / servers[ist]
                elif sched in _BUFFERED_SCHED:
                    if has_svc_ist[kk]:
                        waiting = sum(1 for cl in buffers[ind] if cl == kk + 1)
                        in_service = current_pop - waiting
                        nsrv = servers[ist]
                        UN[ist, kk] += (in_service / nsrv) * dt

        # True-BAS held jobs in the destination convention (BUG-82): off the
        # holding station, onto the target; an INF holder stops counting them busy.
        if bas.on:
            for _bind in bas.nodes:
                _h = bas.held[_bind]
                if not np.any(_h > 0):
                    continue
                _bist = bas.ist[_bind]
                for _k in range(_h.size):
                    if _h[_k] <= 0:
                        continue
                    _r, _jst, _s = bas.dec[_bind][_k]
                    QN[_bist, _r] -= _h[_k] * dt
                    QN[_jst, _s] += _h[_k] * dt
                    if bas.is_inf[_bind]:
                        UN[_bist, _r] -= _h[_k] * dt
        # Servers held for a REPLY count in QLen and Util of the calling class (_Rep).
        if rep.on:
            for _rind in rep.nodes:
                _rh = rep.held[_rind]
                if not np.any(_rh > 0):
                    continue
                _rist = rep.ist[_rind]
                QN[_rist, :] += _rh * dt
                reply_int[_rist, :] += _rh * dt
                if rep.servers[_rind] > 0 and np.isfinite(rep.servers[_rind]):
                    UN[_rist, :] += _rh / rep.servers[_rind] * dt
        # Block B of every retrieval cache (merged requests), per read class.
        for _cind, _rc_orig in cache_b_nodes:
            _buf = buffers[_cind]
            _boff = len(_buf) - len(_rc_orig)
            for _j, _oc in enumerate(_rc_orig):
                _v = _buf[_boff + _j]
                if _v:
                    cache_bint[_cind, _oc] += _v * dt

        sim_time = tau_fire
        cache_changed = False
        if is_cache_rx[kfire]:
            # cache access: read-class job draws an item, hit/miss decided vs buffers[cacheNode], replacement applied; mirrors State.afterEventCache.
            cn, rdc = fromIR[kfire]
            out_class, new_contents, cache_cat, cache_rel = _cache_access(sn, cn, rdc, buffers[cn])
            buffers[cn] = new_contents
            nvec[fromIdx[kfire]] -= 1.0            # consume the read-class job
            dest_pos = None
            if out_class >= 0:
                if cache_cat == 4:
                    # BEGIN retrieval routes the job to the fetch queue's destination rather than leaving it at the cache (else the cache-access reaction fires again).
                    dest_pos = int(cache_retr_dest[cn, out_class])
                else:
                    # hit or miss/completion produces the class at the SAME cache node; counted per produced class for hit/miss probability reconstruction.
                    dest_pos = int(smap.ph_off[cn, out_class])
                    cache_prod[cn, out_class] += 1.0
                nvec[dest_pos] += 1.0
            # out_class < 0 is a delayed hit merged onto a pending fetch: it produces nothing now.
            # It is released later in the hit class, so counting it here is the only way to tell
            # a delayed hit from a true hit in cache_prod.
            if out_class < 0:
                cache_dly[cn, rdc] += 1.0
            for hc, cnt in cache_rel:
                # a completing fetch also releases its merged requests, each as a delayed hit in its own hit class.
                nvec[int(smap.ph_off[cn, hc])] += float(cnt)
                cache_prod[cn, hc] += float(cnt)
            cache_changed = True
        else:
            src_row = fromIdx[kfire]
            dest_pos = _fire_reaction(kfire, nvec, S, routing, src_row, jsq_flags, R, fcr, fromIR, sq_k, balk, sig, buffers, mi, rr, smap, fcr_buf, sn=sn, is_phase=is_phase, block=block)

            if dest_pos == _BLOCKED and bas.on and fromIR[kfire][0] in bas.held \
                    and kfire < n_dep_only and not is_phase[kfire]:
                # True BAS: the refused completion is the BECOME-BLOCKED move when its
                # target is a code of the station. One more job held for it; the job
                # stays in place, so only the station's own rates change (free share).
                _bind, _r = fromIR[kfire]
                _jnd = int(smap.node[block.last_dest])
                _k = bas.code_of[_bind].get((_r, int(sn.nodeToStation[_jnd]),
                                             int(smap.cls[block.last_dest])), -1)
                if _k >= 0:
                    bas.held[_bind][_k] += 1.0
                    block_count[_bind, _r] += 1.0
                    for i in range(numReactions):
                        a_old = Ak[i]
                        Ak[i] = a[i](nvec, buffers, svcph)
                        a_new = Ak[i]
                        if i == kfire or a_old <= 0.0:
                            new_tau = (sim_time - np.log(np.random.random()) / a_new) if a_new > 0.0 else float('inf')
                        elif a_new <= 0.0:
                            new_tau = float('inf')
                        else:
                            new_tau = (a_old / a_new) * (pq.get_key(i) - sim_time) + sim_time
                        pq.update(i, new_tau)
                    n += 1
                    continue
            if dest_pos == _BLOCKED:
                # The departure did not happen: no slot, no buffer and no
                # controller moved, so every propensity is what it was and only
                # this reaction's clock is redrawn. Exact by memorylessness, and
                # the same null event the CTMC represents by dropping the arc.
                # It still consumes a sample because the estimators integrate
                # over TIME, which advanced, so charging it costs nothing.
                a_new = Ak[kfire]
                pq.update(kfire, (sim_time - np.log(np.random.random()) / a_new)
                          if a_new > 0.0 else float('inf'))
                block_count[fromIR[kfire][0], fromIR[kfire][1]] += 1.0
                n += 1
                continue

            # a self-looping class re-enters the same node/class; at a buffered station point dest_pos at the source slot so _update_buffers rejoins the buffer.
            if (dest_pos < 0 and not is_renege[kfire] and not is_retry[kfire]
                    and not is_poll_sw[kfire] and _isslc[fromIR[kfire][1]]):
                dest_pos = src_row

        svc_changed = False
        if is_retry[kfire]:
            # a successful retry moves an orbiting job to the free server; population is unchanged, only the orbit shrinks.
            _ind, _r = fromIR[kfire]
            for _b in range(len(buffers[_ind])):
                if buffers[_ind][_b] == _r + 1:
                    del buffers[_ind][_b]
                    break
        elif is_renege[kfire]:
            # reneging removes a waiting job (frees no server, promotes nothing); memoryless patience makes all waiting jobs of the class exchangeable.
            _ind, _r = fromIR[kfire]
            for _b in range(len(buffers[_ind])):
                if buffers[_ind][_b] == _r + 1:
                    del buffers[_ind][_b]
                    break
        elif is_phase[kfire] and bufph_node[fromIR[kfire][0]]:
            # a buffered-PH phase transition moves one in-service job between its own phases; frees no server, changes only svcph.
            _ind, _r = fromIR[kfire]
            svcph[_ind][_r, int(phase_from[kfire])] -= 1.0
            svcph[_ind][_r, int(phase_to[kfire])] += 1.0
            svc_changed = True
        elif is_cache_rx[kfire]:
            # The cache access already updated the cache contents and moved the job
            # to the hit/miss class above; there is no job buffer at a cache node.
            pass
        else:
            _no_promote = False
            _arr_in_svc = False
            if rep.on:
                # A calling departure keeps its server; a REPLY arrival releases it.
                _sind, _sr = fromIR[kfire]
                if kfire < n_dep_only and not is_phase[kfire] and rep.is_call(_sind, _sr):
                    rep.held[_sind][_sr] += 1.0
                    mi[_sind] -= 1.0
                    _no_promote = True
                if dest_pos is not None and dest_pos >= 0:
                    _jnd = int(smap.node[dest_pos])
                    _cr = rep.releases(_jnd, int(smap.cls[dest_pos]))
                    if _cr >= 0:
                        rep.held[_jnd][_cr] -= 1.0
                        mi[_jnd] += 1.0
                        _arr_in_svc = True
            svc_changed = _update_buffers(kfire, nvec, buffers, fromIR, dest_pos, mi, R,
                                          sn, smap, svcph, bufph_node, is_buf_svc, dep_phase,
                                          start_count, preempt_count, no_promote=_no_promote,
                                          arrival_in_service=_arr_in_svc)
            if _no_promote or _arr_in_svc:
                svc_changed = True

        # polling controller advance (DEP/SWITCH/parked-arrival) mirrors State.afterEventStation and forces a full propensity refresh.
        poll_changed = False
        if poll_on:
            src_node = fromIR[kfire][0]
            if is_poll_sw[kfire]:
                pind = int(poll_sw_node[kfire])
                pinfo = poll_info[pind]
                ctrl = buffers[pind]
                posS = int(ctrl[1]); swkS = int(ctrl[2])
                D0S = pinfo['sw_d0'][posS]
                KswS = int(pinfo['ksw'][posS])
                w = np.zeros(KswS + 1)
                for kd in range(KswS):
                    if (kd + 1) != swkS and D0S[swkS - 1, kd] > 0:
                        w[kd] = D0S[swkS - 1, kd]
                w[KswS] = max(0.0, -float(np.sum(D0S[swkS - 1, :])))  # absorption
                pick = _draw_from_dist(w)
                if pick < KswS and (pick + 1) != swkS:
                    buffers[pind] = [2, posS, pick + 1, 0]   # internal phase advance
                else:
                    nbufS = _class_counts(nvec, smap, pind)
                    qS, mdS, bgS = polling_next(pinfo, posS, nbufS, R, arrived=True)
                    buffers[pind] = _poll_land_ctrl(pinfo, qS, mdS, bgS)
                poll_changed = True
            elif is_poll[src_node] and kfire < n_dep_only and not is_phase[kfire]:
                pinfo = poll_info[src_node]
                ctrl = buffers[src_node]
                posD = int(ctrl[1]); ctrD = int(ctrl[3])
                nbufD = _class_counts(nvec, smap, src_node)   # after the departure
                ptype = pinfo['ptype']
                if ptype == PollingType.EXHAUSTIVE:
                    ctrnextD = 0;          goonD = nbufD[posD] > 0
                elif ptype in (PollingType.GATED, PollingType.GLIMITED):
                    ctrnextD = ctrD - 1;   goonD = ctrnextD > 0
                elif ptype == PollingType.KLIMITED:
                    ctrnextD = ctrD - 1;   goonD = ctrnextD > 0 and nbufD[posD] > 0
                else:  # DECREMENTING
                    ctrnextD = ctrD;       goonD = nbufD[posD] > ctrD
                if goonD:
                    buffers[src_node] = [1, posD, 0, ctrnextD]
                else:
                    qD, mdD, bgD = polling_next(pinfo, posD, nbufD, R, arrived=False)
                    buffers[src_node] = _poll_land_ctrl(pinfo, qD, mdD, bgD)
                poll_changed = True
            if dest_pos is not None and dest_pos >= 0:
                jnd = int(smap.node[dest_pos])
                if is_poll[jnd]:
                    ctrlA = buffers[jnd]
                    if len(ctrlA) >= 1 and int(ctrlA[0]) == 0:   # parked server woken
                        pinfoA = poll_info[jnd]
                        nbufA = _class_counts(nvec, smap, jnd)    # includes the arrival
                        qA, mdA, bgA = polling_next(pinfoA, int(ctrlA[1]), nbufA, R, arrived=True)
                        buffers[jnd] = _poll_land_ctrl(pinfoA, qA, mdA, bgA)
                        poll_changed = True

        # WAITQ: admit parked jobs whose regions this firing may have relieved.
        # A release changes populations at arbitrary destination nodes.
        n_released = 0
        if fcr.on and fcr.any_waitq:
            n_released, rel_changed = _fcr_release_cascade(fcr, nvec, buffers, fcr_buf,
                                                           mi, R, sn, smap, svcph, bufph_node,
                                                           start_count, preempt_count)
            svc_changed = svc_changed or rel_changed

        # True BAS: every held job whose target now admits it transfers at once.
        if bas.on and bas.any_held():
            if _bas_transfer_cascade(bas, block, nvec, buffers, fromIR, fromIdx, n_dep_only,
                                     is_phase, mi, R, sn, smap, svcph, bufph_node, is_buf_svc,
                                     dep_phase, start_count, preempt_count, xfer_count):
                svc_changed = True

        # a polling move, WAITQ release, or svcph update changes rates outside the fired reaction's static dependency set, so any forces a full refresh.
        refresh_set = range(numReactions) if (poll_changed or n_released > 0 or svc_changed or cache_changed) else D[kfire]
        for i in refresh_set:
            a_old = Ak[i]
            Ak[i] = a[i](nvec, buffers, svcph)
            a_new = Ak[i]
            if i == kfire:
                new_tau = (sim_time - np.log(np.random.random()) / a_new) if a_new > 0.0 else float('inf')
            elif a_new <= 0.0:
                new_tau = float('inf')
            elif a_old <= 0.0:
                # Reaction was dormant, now active - no residual time to rescale
                new_tau = sim_time - np.log(np.random.random()) / a_new
            else:
                new_tau = (a_old / a_new) * (pq.get_key(i) - sim_time) + sim_time
            pq.update(i, new_tau)

        n += 1
        if bm is not None and n > n_warm and (n - n_warm) % bm['every'] == 0 and bm['k'] < bm['B']:
            _bk = bm['k']
            bm['Q'][_bk] = QN
            bm['U'][_bk] = UN
            _Tb = TN.copy()
            for _ist in range(M):
                _Tb[_ist, :] -= block_count[int(sn.stationToNode[_ist]), :]
                _Tb[_ist, :] += xfer_count[int(sn.stationToNode[_ist]), :]
            bm['T'][_bk] = _Tb
            bm['H'][_bk] = reply_int
            bm['t'][_bk] = total_time
            bm['k'] = _bk + 1

    StartN = np.zeros((M, R))
    PreemptN = np.zeros((M, R))
    if total_time > 0:
        for _ist in range(M):
            _ind = int(sn.stationToNode[_ist])
            # counts of events over the simulated time: a rate, like TN
            StartN[_ist, :] = start_count[_ind, :] / total_time
            PreemptN[_ist, :] = preempt_count[_ind, :] / total_time
    TNnet = TN.copy()
    for _ist in range(M):
        # net the blocked firings out of the departure-rate integral, and add the
        # true-BAS transfers, which are departures no reaction fired
        TNnet[_ist, :] -= block_count[int(sn.stationToNode[_ist]), :]
        TNnet[_ist, :] += xfer_count[int(sn.stationToNode[_ist]), :]
    QN, UN, TN = _nrm_normalize(QN, UN, TNnet, total_time, sn, servers, rate_util)
    batch_stats = _nrm_batch_stats(bm, sn, servers, rate_util)
    # servers held for a REPLY are in QLen and Util, not in RespT (_Rep)
    held_mean = reply_int / total_time if total_time > 0 else np.zeros((M, K))

    for kk in range(K):
        XN[kk] = TN[int(sn.refstat[kk]), kk]
        for ist in range(M):
            RN[ist, kk] = (QN[ist, kk] - held_mean[ist, kk]) / TN[ist, kk] if TN[ist, kk] > 0 else 0.0
        if XN[kk] > 0 and kk < len(NK) and np.isfinite(NK[kk]):
            CN[kk] = NK[kk] / XN[kk]

    for arr in (QN, UN, RN, XN, TN, CN):
        np.nan_to_num(arr, copy=False, nan=0.0)

    # measured hit/miss probs written to each Cache nodeparam for getAvgNode reconstruction; arrays sized to nclasses to cover internal retrieval classes.
    for ind in range(sn.nnodes):
        if is_cache_node[ind]:
            npm = sn.nodeparam[ind]
            ahp = np.full(R, np.nan)
            amp = np.full(R, np.nan)
            adhp = np.zeros(R)
            has_delayed = False
            hitcl = np.atleast_1d(_np_get(npm, 'hitclass', [])).astype(int)
            misscl = np.atleast_1d(_np_get(npm, 'missclass', [])).astype(int)
            for r in range(R):
                if is_cache_read[ind, r] and r < len(hitcl) and hitcl[r] >= 0:
                    hc = int(hitcl[r]); mc = int(misscl[r])
                    tot = cache_prod[ind, hc] + cache_prod[ind, mc]
                    if tot > 0:
                        # cache_prod[hc] already contains the released delayed hits,
                        # so carve them out rather than adding a fourth share.
                        dly = cache_dly[ind, r]
                        ahp[r] = max(cache_prod[ind, hc] - dly, 0.0) / tot
                        amp[r] = cache_prod[ind, mc] / tot
                        adhp[r] = dly / tot
                        if dly > 0:
                            has_delayed = True
            # Retrieval-system expected latency (eq. latency tot), the estimator of
            # the serial engine (SolverSSA._compute_retrieval_latency_ssa, MATLAB
            # solver_ssa_analyzer_serial): Z_r = (inflight_r + d_r) / (hit_r +
            # miss_r departure rate at the cache), inflight_r the population of
            # the retrieval classes of read class r (QN), d_r the time average
            # of block B, and the hit-class departures already holding the
            # released delayed hits. Only a cache with a retrieval system gets one.
            lat = None
            rsqi = _np_get(npm, 'retrieval_system_queue_indices', None)
            rpc = _np_get(npm, 'retrieval_classes', None)
            if isinstance(rsqi, dict) and rpc is not None and any(rsqi.get(r) for r in range(R)):
                rpc_arr = np.atleast_2d(np.asarray(rpc))
                lat = np.full(R, np.nan)
                for r in range(R):
                    if not rsqi.get(r):
                        continue
                    inflight = 0.0
                    if r < rpc_arr.shape[1]:
                        for i in range(rpc_arr.shape[0]):
                            rc = int(rpc_arr[i, r])
                            if 0 <= rc < QN.shape[1]:
                                inflight += float(np.sum(QN[:, rc]))
                    read_rate = 0.0
                    if total_time > 0:
                        if r < len(hitcl) and hitcl[r] >= 0:
                            read_rate += cache_prod[ind, int(hitcl[r])] / total_time
                        if r < len(misscl) and misscl[r] >= 0:
                            read_rate += cache_prod[ind, int(misscl[r])] / total_time
                    if read_rate > GlobalConstants.Zero:
                        lat[r] = (inflight + cache_bint[ind, r] / total_time) / read_rate
                    else:
                        from ...io.logging import line_warning
                        line_warning('solver_ssa_nrm',
                                     'Cache receives no read requests; reporting NaN expected latency.')
            if isinstance(npm, dict):
                npm['actualhitprob'] = ahp
                npm['actualmissprob'] = amp
                if has_delayed:
                    npm['actualdelayedhitprob'] = adhp
                if lat is not None:
                    npm['actualresidt'] = lat
            else:
                npm.actualhitprob = ahp
                npm.actualmissprob = amp
                if has_delayed:
                    npm.actualdelayedhitprob = adhp
                if lat is not None:
                    npm.actualresidt = lat

    ret = SolverSSAReturn()
    ret.Q = QN
    ret.U = UN
    ret.R = RN
    ret.T = TN
    ret.C = CN.reshape(1, K)
    ret.X = XN.reshape(1, K)
    # TN at Immediate stations from flow balance before ArvR is derived from it
    from .imm_tput_balance import ssa_imm_tput_balance
    ssa_imm_tput_balance(sn, ret.Q, ret.R, ret.T, ret.C, ret.X)
    ret.A = _arvr_from_tput(sn, ret.T)
    # derived START/PREEMPT rates, counted by the engine itself
    ret.startRate = StartN
    ret.preemptRate = PreemptN
    ret.total_time = total_time
    ret.samples = n
    ret.timedOut = _wc.fired
    ret.method = 'nrm'
    ret.batch_stats = batch_stats
    return ret


# =============================================================================
# Stochastic Petri net (Place / Transition) via the Next-Reaction Method
#
# A Place holds a per-class token count (a population slot of the state vector);
# a timed Transition mode is a reaction whose stoichiometry column is the arc
# incidence -- input (enabling) arcs consume, output (firing) arcs produce.
# Enabling is a propensity gate (all input places at or above their arc weight,
# every inhibitor place strictly below its threshold); a single-server mode
# fires at its exponential rate, an infinite/k-server mode at that rate times
# its enabling degree. Each firing applies the mode's stoichiometry once, the
# atomic GSPN firing shared by the exact CTMC (single server), JMT and standard GSPN tools.
# IMMEDIATE modes fire in zero time and are resolved by vanishing-marking
# elimination (see _spn_collapse). A non-exponential firing distribution needs
# per-mode in-flight phase state the reaction network does not carry and is
# rejected here (the featset routes such nets to CTMC/JMT).
# =============================================================================
def _spn_is_immediate(t) -> bool:
    """True if a per-mode timing strategy denotes an immediate transition. The
    strategy may arrive as a TimingStrategy enum (value 1), or the legacy string
    'IMMEDIATE'."""
    if t is None:
        return False
    name = getattr(t, 'name', None)
    if name is not None:
        return name == 'IMMEDIATE'
    try:
        return int(t) == 1
    except (TypeError, ValueError):
        return str(t).upper() == 'IMMEDIATE'


class _SpnRx:
    """One transition-mode reaction of a stochastic Petri net."""
    __slots__ = ('node', 'mode', 'Svec', 'en_slot', 'en_w', 'inh_slot',
                 'inh_thr', 'base_rate', 'nservers', 'weight', 'prio',
                 'flow_q', 'flow_rate', 'guard_q', 'guard_sgn', 'guard_thr',
                 'imp_q', 'imp_d', 'fdep_q', 'fdep_fun', 'flow_fun', 'flow_read', 'gdep', 'gdep_read')

    def __init__(self):
        # Fluid arcs (FSPN), each place named by its fluid index q; empty for a token-only mode or a Source arrival.
        self.flow_q = []
        self.flow_rate = []
        self.guard_q = []
        self.guard_sgn = []
        self.guard_thr = []
        self.imp_q = []
        self.imp_d = []
        self.fdep_q = []
        self.fdep_fun = []
        # marking-dependent flow multipliers aligned with flow_q (None: unit), and the firing multiplier g with its read rows
        self.flow_fun = []
        self.flow_read = []
        self.gdep = None
        self.gdep_read = []


def _spn_build_mode(sn, smap, ind, m, tp, NS, fq=None):
    """Assemble the reaction record of transition ``ind`` mode ``m``.

    Enabling/firing/inhibiting are (nnodes, nclasses) matrices; a nonzero entry
    at (place, class) decodes to the slot ``ph_off[place, class]``.
    """
    R = sn.nclasses
    rec = _SpnRx()
    rec.node = ind
    rec.mode = m
    Svec = np.zeros(NS)
    en_slot = []
    en_w = []
    en = np.atleast_2d(np.asarray(tp.enabling[m], dtype=float))
    fir = np.atleast_2d(np.asarray(tp.firing[m], dtype=float))
    inh = np.atleast_2d(np.asarray(tp.inhibiting[m], dtype=float))
    for p in range(sn.nnodes):
        for c in range(R):
            w = en[p, c]
            if w > 0.0:
                slot = int(smap.ph_off[p, c])
                en_slot.append(slot)
                en_w.append(w)
                Svec[slot] -= w
            fw = fir[p, c]
            if fw > 0.0:
                Svec[int(smap.ph_off[p, c])] += fw
    inh_slot = []
    inh_thr = []
    for p in range(sn.nnodes):
        for c in range(R):
            thr = inh[p, c]
            if not np.isinf(thr):
                inh_slot.append(int(smap.ph_off[p, c]))
                inh_thr.append(thr)
    rec.Svec = Svec
    rec.en_slot = np.asarray(en_slot, dtype=int)
    rec.en_w = np.asarray(en_w, dtype=float)
    rec.inh_slot = np.asarray(inh_slot, dtype=int)
    rec.inh_thr = np.asarray(inh_thr, dtype=float)
    rec.base_rate = 0.0
    if not _spn_is_immediate(tp.timingstrategies[m]):
        fK = tp.firingphases[m] if m < len(np.atleast_1d(tp.firingphases)) else np.nan
        proc = tp.firingproc[m] if m < len(tp.firingproc) else None
        if np.isnan(fK) or fK != 1.0 or proc is None or len(proc) < 2:
            raise LineUnsupportedError(
                "Transition node %d mode %d has non-exponential firing, which the "
                "NRM SPN path does not support." % (ind, m), error_id='LINE:unsupported:NonExponential')
        D1 = np.atleast_2d(np.asarray(proc[1], dtype=float))
        rec.base_rate = float(np.sum(D1))
    ns = float(np.atleast_1d(tp.nmodeservers)[m])
    if np.isinf(ns):
        ns = float(GlobalConstants.MaxInt)
    rec.nservers = ns
    rec.weight = float(np.atleast_1d(tp.fireweight)[m])
    rec.prio = float(np.atleast_1d(tp.firingprio)[m])
    # Fluid arcs, with each place named by its fluid index q = fq[node].
    if fq is not None and getattr(tp, 'fluidrate', None):
        fr = np.asarray(tp.fluidrate[m], dtype=float).reshape(-1, 2)
        rec.flow_q = [int(fq[int(p)]) for p in fr[:, 0]]
        rec.flow_rate = [float(x) for x in fr[:, 1]]
        gd = np.asarray(tp.fluidguard[m], dtype=float).reshape(-1, 3)
        rec.guard_q = [int(fq[int(p)]) for p in gd[:, 0]]
        rec.guard_sgn = [float(x) for x in gd[:, 1]]
        rec.guard_thr = [float(x) for x in gd[:, 2]]
        im = np.asarray(tp.fluidimpulse[m], dtype=float).reshape(-1, 2)
        rec.imp_q = [int(fq[int(p)]) for p in im[:, 0]]
        rec.imp_d = [float(x) for x in im[:, 1]]
        for (pnode, fun) in tp.fluiddep[m]:
            rec.fdep_q.append(int(fq[int(pnode)]))
            rec.fdep_fun.append(fun)
        rec.flow_fun = [None] * fr.shape[0]
        rec.flow_read = [[] for _ in range(fr.shape[0])]
        ffl = getattr(tp, 'fluidflowdep', None)
        for d in ((ffl[m] or []) if ffl is not None and m < len(ffl) else []):
            t = int(np.flatnonzero(fr[:, 0] == d['node'])[0])
            rec.flow_fun[t] = d['fun']
            rec.flow_read[t] = [int(r) for r in d['read']]
    # the marking-dependent firing multiplier, read on the input places as the
    # serial engine reads it; both the discrete and the fluid run loops apply it
    fdl = getattr(tp, 'firingdep', None)
    if (not _spn_is_immediate(tp.timingstrategies[m]) and fdl is not None and m < len(fdl)
            and fdl[m] is not None):
        rec.gdep = fdl[m]
        rec.gdep_read = [int(i) for i in np.flatnonzero(np.any(en > 0, axis=1))]
    return rec


def _spn_en_degree(nvec, rx) -> float:
    """Enabling degree of a mode: min over input arcs of floor(tokens/weight),
    zeroed by any active inhibitor arc. A mode with no input arc is single."""
    for i in range(rx.inh_slot.shape[0]):
        if nvec[rx.inh_slot[i]] >= rx.inh_thr[i]:
            return 0.0
    if rx.en_slot.shape[0] == 0:
        return 1.0
    d = np.inf
    for i in range(rx.en_slot.shape[0]):
        d = min(d, np.floor(nvec[rx.en_slot[i]] / rx.en_w[i]))
    return d


def _spn_prop(nvec, rx) -> float:
    """Propensity of a timed mode: exponential rate times the effective server
    count, min(enabling degree, mode servers)."""
    d = _spn_en_degree(nvec, rx)
    eff = min(d, rx.nservers)
    if eff <= 0.0:
        return 0.0
    return rx.base_rate * eff


def _spn_weighted_draw(w) -> int:
    """Index drawn in proportion to the nonnegative weight vector ``w``."""
    tot = float(np.sum(w))
    if tot <= 0.0:
        return 0
    c = np.cumsum(w) / tot
    idx = np.where(c > np.random.random())[0]
    return int(idx[0]) if idx.size > 0 else (len(w) - 1)


def _spn_collapse(nvec, imm, maxsteps) -> None:
    """Vanishing-marking elimination. Fire enabled immediate transitions until
    the marking is tangible: highest firing priority first, ties resolved in
    proportion to firing weight. Immediate firings take zero time and advance no
    clock, so the timed race only ever samples from tangible markings."""
    if not imm:
        return
    steps = 0
    while True:
        enabled = [m for m in range(len(imm)) if _spn_en_degree(nvec, imm[m]) >= 1.0]
        if not enabled:
            return
        prios = np.array([imm[m].prio for m in enabled])
        maxp = prios.max()
        top = [enabled[i] for i in range(len(enabled)) if prios[i] == maxp]
        if len(top) == 1:
            pick = top[0]
        else:
            w = np.array([imm[m].weight for m in top])
            pick = top[_spn_weighted_draw(w)]
        nvec += imm[pick].Svec
        steps += 1
        if steps > maxsteps:
            raise LineInputError(
                "Immediate-transition livelock: the vanishing-marking collapse "
                "did not reach a tangible marking.", error_id='LINE:input:Model')


class _SpnTables:
    """Timed and immediate SPN modes as plain Python lists, for the scalar run loop of
    ``_solver_ssa_nrm_spn`` (see P265 there). ``props`` is ``_spn_prop`` and ``collapse`` is
    ``_spn_collapse`` over these lists, with the same results and the same random draws."""

    def __init__(self, rx, imm, NS):
        def arcs(r):
            return ([(int(s), float(t)) for s, t in zip(r.inh_slot, r.inh_thr)],
                    [(int(s), float(w)) for s, w in zip(r.en_slot, r.en_w)])
        self.rx = [arcs(r) + (float(r.base_rate), float(r.nservers)) for r in rx]
        self.imm = [arcs(r) for r in imm]
        self.imm_prio = [float(r.prio) for r in imm]
        self.imm_weight = [float(r.weight) for r in imm]
        self.imm_delta = [[(int(j), float(r.Svec[j])) for j in np.flatnonzero(r.Svec)] for r in imm]
        self._draw_cache = {}

    @staticmethod
    def degree(nv, inh, en):
        for s, t in inh:
            if nv[s] >= t:
                return 0.0
        if not en:
            return 1.0
        d = np.inf
        for s, w in en:
            d = min(d, float(math.floor(nv[s] / w)))
        return d

    def props(self, nv):
        out = []
        for inh, en, base, nsrv in self.rx:
            eff = min(self.degree(nv, inh, en), nsrv)
            out.append(base * eff if eff > 0.0 else 0.0)
        return out

    def _draw(self, top):
        # _spn_weighted_draw with the cumulative weights of each tie set computed once, by the same numpy calls
        key = tuple(top)
        c = self._draw_cache.get(key)
        if c is None:
            w = np.array([self.imm_weight[m] for m in top])
            tot = float(np.sum(w))
            c = None if tot <= 0.0 else [float(x) for x in np.cumsum(w) / tot]
            self._draw_cache[key] = c
        if c is None:
            return 0
        u = np.random.random()
        for i, ci in enumerate(c):
            if ci > u:
                return i
        return len(c) - 1

    def collapse(self, nv, maxsteps):
        if not self.imm:
            return
        steps = 0
        while True:
            enabled = [m for m, (inh, en) in enumerate(self.imm) if self.degree(nv, inh, en) >= 1.0]
            if not enabled:
                return
            maxp = max(self.imm_prio[m] for m in enabled)
            top = [m for m in enabled if self.imm_prio[m] == maxp]
            pick = top[0] if len(top) == 1 else top[self._draw(top)]
            for j, v in self.imm_delta[pick]:
                nv[j] += v
            steps += 1
            if steps > maxsteps:
                raise LineInputError(
                    "Immediate-transition livelock: the vanishing-marking collapse "
                    "did not reach a tangible marking.", error_id='LINE:input:Model')


def _solver_ssa_nrm_spn(sn, options, samples) -> SolverSSAReturn:
    """Next-Reaction Method run for a stochastic Petri net."""
    R = sn.nclasses
    I = sn.nnodes
    M = sn.nstations
    K = sn.nclasses
    smap = _Smap(sn, I, R)
    NS = smap.NS

    rx: List[_SpnRx] = []      # timed modes
    imm: List[_SpnRx] = []     # immediate modes
    # consumers[(place,class)] indexes timed modes consuming from that place/class; Place throughput is their aggregate firing rate.
    consumers = {}
    # Fluid places (FSPN): one real level each, indexed q = fq[node].
    from ...sn.fluid_places import sn_is_fluid_place
    fq = [-1] * I
    fl = _SpnFluid()
    for ind in range(I):
        if sn.nodetype[ind] == NodeType.PLACE and sn_is_fluid_place(sn, ind):
            np_f = sn.nodeparam[ind]
            fq[ind] = len(fl.node)
            fl.node.append(ind)
            fl.ist.append(int(sn.nodeToStation[ind]))
            fl.cap.append(float(np_f['fluidcap']))
            fl.f0.append(float(np_f['fluidinit']))
    for ind in range(I):
        if sn.nodetype[ind] != NodeType.TRANSITION:
            continue
        tp = sn.nodeparam[ind]
        nmodes = int(getattr(tp, 'nmodes', 0) if not isinstance(tp, dict)
                     else tp.get('nmodes', 0))
        for m in range(nmodes):
            # A marking-dependent firing rate (set_firing_rate_dependence) is carried
            # on the record (rec.gdep, read on the input places) and applied to the
            # propensity at every refresh of the run loop, as the serial engine's
            # after_global_event applies it on the marking it leaves.
            rec = _spn_build_mode(sn, smap, ind, m, tp, NS, fq)
            if _spn_is_immediate(tp.timingstrategies[m]):
                imm.append(rec)
            else:
                rx.append(rec)
                ridx = len(rx) - 1
                for a in range(rec.en_slot.shape[0]):
                    p = int(smap.node[rec.en_slot[a]])
                    c = int(smap.cls[rec.en_slot[a]])
                    consumers.setdefault((p, c), []).append(ridx)
    # Source arrivals get reactions (Poisson thinning per routed Place-class edge; not a Transition); producers[(node,class)] indexes them for throughput.
    from ....constants import ProcessType
    exp_id = int(ProcessType.EXP.value)
    rtnodes = np.asarray(sn.rtnodes, dtype=float)
    procid = (np.atleast_2d(np.asarray(sn.procid, dtype=object))
              if getattr(sn, 'procid', None) is not None else None)
    producers = {}
    for ind in range(I):
        if sn.nodetype[ind] != NodeType.SOURCE:
            continue
        ist = int(sn.nodeToStation[ind])
        for r in range(R):
            lam = sn.rates[ist, r]
            if np.isnan(lam) or lam <= 0.0:
                continue
            if procid is not None and ist < procid.shape[0] and r < procid.shape[1]:
                v = procid[ist, r]
                if v is not None and not (isinstance(v, float) and np.isnan(v)):
                    vid = int(v.value) if hasattr(v, 'value') else int(v)
                    if vid != exp_id:
                        raise LineUnsupportedError(
                            "Source node %d class %d has a non-exponential arrival, "
                            "which the NRM SPN path does not support." % (ind, r), error_id='LINE:unsupported:NonExponential')
            found_place = False
            for jnd in range(I):
                if sn.nodetype[jnd] != NodeType.PLACE:
                    continue
                for s in range(R):
                    p = rtnodes[ind * R + r, jnd * R + s]
                    if p <= 0.0:
                        continue
                    found_place = True
                    rec = _SpnRx()
                    rec.node = ind
                    rec.mode = -1   # arrival, not a transition mode
                    Svec = np.zeros(NS)
                    Svec[int(smap.ph_off[jnd, s])] += 1.0
                    rec.Svec = Svec
                    rec.en_slot = np.asarray([], dtype=int)
                    rec.en_w = np.asarray([], dtype=float)
                    rec.inh_slot = np.asarray([], dtype=int)
                    rec.inh_thr = np.asarray([], dtype=float)
                    rec.base_rate = float(lam) * float(p)   # Poisson thinning
                    rec.nservers = 1.0                      # constant propensity
                    rec.weight = 1.0
                    rec.prio = 1.0
                    rx.append(rec)
                    producers.setdefault((ind, r), []).append(len(rx) - 1)
            if not found_place:
                raise LineUnsupportedError(
                    "Source node %d class %d does not route to any Place; the NRM "
                    "SPN path needs a Source->Place arc." % (ind, r), error_id='LINE:unsupported:Structure')

    nR = len(rx)
    if nR == 0:
        raise LineInputError(
            "Stochastic Petri net has no timed reaction; nothing to simulate.", error_id='LINE:input:Model')

    # finite-capacity Place DROP: precompute per-slot/per-place caps and each reaction's deposits so the clamp touches only what grew (JMT/CTMC loss).
    pcap_slot = np.full(NS, np.inf)          # per-(place,class) slot cap
    place_total_caps = []                    # (total_cap, [slots]) per capped place
    for ind in range(I):
        if sn.nodetype[ind] != NodeType.PLACE or not sn.isstateful[ind]:
            continue
        ist = int(sn.nodeToStation[ind])
        slots_here = []
        for c in range(R):
            slot = int(smap.ph_off[ind, c])
            slots_here.append(slot)
            cc = sn.classcap[ist, c] if ist < np.asarray(sn.classcap).shape[0] else np.inf
            if np.isfinite(cc):
                pcap_slot[slot] = float(cc)
        tcap = sn.cap[ist] if ist < np.asarray(sn.cap).flatten().shape[0] else np.inf
        if np.isfinite(tcap):
            place_total_caps.append((float(tcap), slots_here))
    _has_place_caps = np.isfinite(pcap_slot).any() or len(place_total_caps) > 0
    dep_slots = [np.where(rec.Svec > 0.0)[0] for rec in rx]

    def _apply_place_caps(nv, deposited):
        # Drop tokens that a firing pushed above a place's per-class or total cap.
        for j in deposited:
            if nv[j] > pcap_slot[j]:
                nv[j] = pcap_slot[j]
        for tcap, slots in place_total_caps:
            excess = float(np.sum(nv[slots])) - tcap
            if excess > 0.0:
                for j in deposited:
                    if excess <= 0.0:
                        break
                    if j in slots and nv[j] > 0.0:
                        d = min(excess, nv[j])
                        nv[j] -= d
                        excess -= d

    # Initial marking: token counts per (place, class) from the initial state.
    nvec = np.zeros(NS)
    for ind in range(I):
        if sn.nodetype[ind] != NodeType.PLACE or not sn.isstateful[ind]:
            continue
        state_i = np.atleast_2d(np.asarray(sn.state[int(sn.nodeToStateful[ind])], dtype=float))
        _, nir = toMarginalAggr(sn, ind, state_i)
        nir = np.atleast_1d(np.asarray(nir).flatten())
        for c in range(R):
            v = nir[c] if c < nir.shape[0] else 0.0
            if np.isinf(v):
                raise LineUnsupportedError("Infinite marking at a Place is not supported.", error_id='LINE:unsupported:Unbounded')
            nvec[int(smap.ph_off[ind, c])] = v

    max_imm_steps = 100000  # livelock guard for the vanishing-marking collapse

    # A fluid net runs the piecewise-deterministic loop instead (_spn_fluid_run).
    if len(fl.node) > 0:
        return _spn_fluid_run(sn, options, samples, smap, rx, imm, consumers, producers, nvec, fl,
                              pcap_slot, place_total_caps, _has_place_caps, dep_slots, max_imm_steps,
                              _nrm_warmup(options, samples), _apply_place_caps)

    # ------------------------------------------------------------------
    # Next-Reaction Method run loop
    # ------------------------------------------------------------------
    _spn_collapse(nvec, imm, max_imm_steps)
    # THE RUN LOOP WORKS ON PYTHON FLOATS, NOT ON NUMPY ARRAYS (P265). A Petri net has a handful of modes,
    # so every numpy call in the loop cost more in dispatch than in arithmetic: Tutorial 17's SSA took
    # 18.9s against 0.55s in the JAR. Every operation below is the same IEEE one the array code did,
    # element by element (token counts are integers, so the enabling degrees and caps are exact either
    # way), and the random draws are taken from numpy in the same order, so a seed gives the same bits.
    tk = _SpnTables(rx, imm, NS)
    # the g(marking) multiplier of every mode that carries one, evaluated on the
    # (I x K) input-place marking matrix the serial engine passes to the handle
    gdep_rx = [(k, rx[k].gdep, rx[k].gdep_read) for k in range(nR) if rx[k].gdep is not None]

    def _props(nv_):
        A_ = tk.props(nv_)
        for k_, g_, rows_ in gdep_rx:
            if A_[k_] > 0.0:
                A_[k_] *= float(g_(_spn_mark_mat(nv_, rows_, smap, I, K)))
        return A_
    nv = [float(x) for x in nvec]
    Ak = _props(nv)
    Pk = [float(x) for x in -np.log(np.random.random(nR))]
    Tk = [0.0] * nR
    tau = [(Pk[k] - Tk[k]) / Ak[k] if Ak[k] != 0.0 else np.inf for k in range(nR)]

    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    TN = np.zeros((M, K))
    CN = np.zeros(K)
    XN = np.zeros(K)
    NK = np.asarray(sn.njobs).flatten()
    total_time = 0.0

    n_warm = _nrm_warmup(options, samples)  # warmup discard, as in the queueing-network loop
    warm_pending = n_warm > 0
    n = 0
    from line_solver.api.io import console as _console
    _console.loop('drawing the sample path: %d samples requested', samples)
    _console_every = max(1, samples // 20)
    _wc = _WallClock(options)
    # per (station, class) pair: its token slots and the propensities summed into its throughput
    # (consumers then producers, in the order the scalar loop added them)
    pair_slots = []
    pair_rx = []
    for ist in range(M):
        ind = int(sn.stationToNode[ist])
        for c in range(K):
            sl = smap._cls_slice[ind][c]
            pair_slots.append(list(range(sl.start, sl.stop)))
            pair_rx.append(list(consumers.get((ind, c), ())) + list(producers.get((ind, c), ())))
    npair = M * K
    QNl = [0.0] * npair
    TNl = [0.0] * npair
    rx_delta = [[(int(j), float(rx[k].Svec[j])) for j in np.flatnonzero(rx[k].Svec)] for k in range(nR)]
    pcap_l = [float(x) for x in pcap_slot]
    tcaps_l = [(tcap, [int(j) for j in slots]) for tcap, slots in place_total_caps]
    dep_slots_l = [[int(j) for j in d] for d in dep_slots]

    def _apply_place_caps_list(nv_, deposited):
        # _apply_place_caps on the list marking; token counts are integers, so the sums are exact
        for j in deposited:
            if nv_[j] > pcap_l[j]:
                nv_[j] = pcap_l[j]
        for tcap, slots in tcaps_l:
            excess = float(sum(nv_[j] for j in slots)) - tcap
            if excess > 0.0:
                for j in deposited:
                    if excess <= 0.0:
                        break
                    if j in slots and nv_[j] > 0.0:
                        d = min(excess, nv_[j])
                        nv_[j] -= d
                        excess -= d
    while n < samples:
        if _wc.expired(n):
            break
        if warm_pending and n >= n_warm:
            warm_pending = False
            QNl = [0.0] * npair; TNl = [0.0] * npair; total_time = 0.0
        if (n + 1) % _console_every == 0:
            _console.iter_line((n + 1) // _console_every,
                               'simulated %d of %d samples (%.0f%%), simulated time %.4g',
                               n + 1, samples, 100.0 * (n + 1) / samples, float(total_time))
        kfire = min(range(nR), key=tau.__getitem__)
        dt = tau[kfire]
        if np.isinf(dt):
            raise LineInputError(
                "Deadlock: no transition is enabled. Quitting nrm method.", error_id='LINE:input:Model')
        total_time += dt

        # a Place is an INF station: utilization is its mean token count, throughput is the summed firing rate of modes consuming from it.
        for q in range(npair):
            sl = pair_slots[q]
            tokens = nv[sl[0]] if len(sl) == 1 else float(sum(nv[j] for j in sl))
            QNl[q] += tokens * dt
            depr = 0.0
            for ridx in pair_rx[q]:
                depr += Ak[ridx]
            TNl[q] += depr * dt

        # fire the selected timed mode, then collapse immediate transitions the new marking enabled, applying the DROP clamp before the cascade sees it.
        for j, v in rx_delta[kfire]:
            nv[j] += v
        if _has_place_caps:
            _apply_place_caps_list(nv, dep_slots_l[kfire])
        tk.collapse(nv, max_imm_steps)

        # advance Gibson & Bruck clocks with pre-firing propensities, then refresh every propensity (a firing plus its immediate cascade can touch any place).
        Tk = [Tk[k] + Ak[k] * dt for k in range(nR)]
        Ak = _props(nv)
        Pk[kfire] = Pk[kfire] - float(np.log(np.random.random()))
        tau = [(Pk[k] - Tk[k]) / Ak[k] if Ak[k] != 0.0 else np.inf for k in range(nR)]

        n += 1

    QN[:, :] = np.asarray(QNl, dtype=float).reshape(M, K)
    UN[:, :] = QN
    TN[:, :] = np.asarray(TNl, dtype=float).reshape(M, K)
    if total_time > 0:
        QN /= total_time
        UN /= total_time
        TN /= total_time
    for c in range(K):
        XN[c] = TN[int(sn.refstat[c]), c]
        for ist in range(M):
            RN[ist, c] = QN[ist, c] / TN[ist, c] if TN[ist, c] > 0 else 0.0
        if XN[c] > 0 and c < len(NK) and np.isfinite(NK[c]):
            CN[c] = NK[c] / XN[c]
    for arr in (QN, UN, RN, XN, TN, CN):
        np.nan_to_num(arr, copy=False, nan=0.0)

    ret = SolverSSAReturn()
    ret.Q = QN
    ret.U = UN
    ret.R = RN
    ret.T = TN
    ret.C = CN.reshape(1, K)
    ret.X = XN.reshape(1, K)
    # TN at Immediate stations from flow balance before ArvR is derived from it
    from .imm_tput_balance import ssa_imm_tput_balance
    ssa_imm_tput_balance(sn, ret.Q, ret.R, ret.T, ret.C, ret.X)
    ret.A = _arvr_from_tput(sn, ret.T)
    ret.total_time = total_time
    ret.samples = n
    ret.timedOut = _wc.fired
    ret.method = 'nrm'
    return ret


# =============================================================================
# Fluid stochastic Petri net: the piecewise-deterministic loop
#
# Between two firings the marking is constant, so every fluid level moves
# LINEARLY at the slope its running flows give it: a flow of a timed mode counts
# once per running server, min(enabling degree, servers), and only while every
# guard of the mode holds. Three things end a segment, and the first one wins:
#
#   a FIRING     the Gibson-Bruck clock of a timed mode runs out. A mode whose
#                rate depends on a level has a hazard that varies along the
#                segment; its clock is integrated by quadrature and the firing
#                epoch is a root of the cumulative hazard.
#   a GUARD      a level reaches the threshold of a guard. Nothing fires; the
#                guards are re-read and the immediate modes the crossing enabled
#                fire in zero time, as after a firing.
#   a BOUND      a level reaches 0 or its capacity. Nothing fires; from then on
#                the slope that would carry it out is cut, so an empty place
#                passes on exactly what it receives and a full one admits exactly
#                what it releases.
#
# A firing applies the token stoichiometry and then the mode's IMPULSES, each
# clipped at the bounds: what an impulse would carry past them is lost, as a
# token past a place capacity is. A guard is inclusive ('>=' holds at the
# threshold) and is read with a LOOKAHEAD at the threshold itself: it holds
# there only if the slope keeps it holding, which is what makes a crossing
# switch the guard at the instant of the crossing rather than an epsilon later.
# A guarded flow that pushes its own level back across its own guard has no
# such answer (a sliding mode) and is refused by name.
#
# The level reported is its time average, the outflow (TN) is everything that
# leaves the place: running outflows, cut at the empty level to the inflow, plus
# the part of each negative impulse that was actually there to remove.
# Mirrors MATLAB spnFluidRun in solver_ssa_nrm.m.
# =============================================================================
class _SpnFluid:
    """The fluid places of a net: node, station, capacity and initial level per fluid index q."""

    def __init__(self):
        self.node = []
        self.ist = []
        self.cap = []
        self.f0 = []


def _spn_fluid_run(sn, options, samples, smap, rx, imm, consumers, producers, nvec0, fl,
                   pcap_slot, place_total_caps, has_place_caps, dep_slots, max_imm_steps, n_warm,
                   apply_place_caps) -> SolverSSAReturn:
    """Piecewise-deterministic NRM run of a fluid stochastic Petri net."""
    M = sn.nstations
    K = sn.nclasses
    nR = len(rx)
    nf = len(fl.node)
    cap = np.asarray(fl.cap, dtype=float)
    is_fluid_st = np.zeros(M, dtype=bool)
    is_fluid_st[fl.ist] = True

    f = np.asarray(fl.f0, dtype=float).copy()
    nvec = np.asarray(nvec0, dtype=float).copy()
    OF = np.zeros(nf)
    nvec, f = _spn_collapse_fluid(nvec, f, np.zeros(nf), imm, cap, max_imm_steps, np.zeros(nf))
    if has_place_caps:
        apply_place_caps(nvec, np.arange(nvec.shape[0]))
    Pk = -np.log(np.random.random(nR))
    Tk = np.zeros(nR)

    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    TN = np.zeros((M, K))
    CN = np.zeros(K)
    XN = np.zeros(K)
    QF = np.zeros(nf)
    total_time = 0.0
    NK = np.asarray(sn.njobs).flatten()
    zero_run = 0
    ndet = 0
    gk = np.ones(nR)
    fm = [None] * nR
    has_mark_dep = any(r.gdep is not None or any(fn is not None for fn in r.flow_fun) for r in rx)

    from line_solver.api.io import console as _console
    _console.loop('drawing the sample path: %d samples requested', samples)
    _console_every = max(1, samples // 20)
    _wc = _WallClock(options)
    # per token (station, class) pair: its slots and the reactions summed into its throughput
    pairs = []
    for ist in range(M):
        if is_fluid_st[ist]:
            continue
        ind = int(sn.stationToNode[ist])
        for c in range(K):
            sl = smap._cls_slice[ind][c]
            pairs.append((ist, c, list(range(sl.start, sl.stop)),
                          list(consumers.get((ind, c), ())) + list(producers.get((ind, c), ()))))

    n = 0
    warm_pending = n_warm > 0
    while n < samples:
        if _wc.expired(n):
            break
        if warm_pending and n >= n_warm:
            warm_pending = False
            QN[:, :] = 0.0
            UN[:, :] = 0.0
            TN[:, :] = 0.0
            QF[:] = 0.0
            OF[:] = 0.0
            total_time = 0.0
        if (n + 1) % _console_every == 0:
            _console.iter_line((n + 1) // _console_every,
                               'simulated %d of %d samples (%.0f%%), simulated time %.4g',
                               n + 1, samples, 100.0 * (n + 1) / samples, float(total_time))
        # the marking multipliers hold for the whole segment: only a firing or an immediate collapse changes the marking
        if has_mark_dep:
            gk, fm = _spn_fluid_mark_mul(nvec, rx, smap, sn.nnodes, K)
        eff, v, vin, vout = _spn_fluid_resolve(nvec, f, rx, cap, fm)
        a0 = np.array([rx[k].base_rate * eff[k] * gk[k] for k in range(nR)])

        # the next scheduled non-firing event
        tdet, qdet, fdet = _spn_fluid_next_det(f, v, rx, imm, cap)

        # the next firing, from each clock's remaining unit-rate time
        tau = np.full(nR, np.inf)
        for k in range(nR):
            if a0[k] > 0:
                tau[k] = _spn_fluid_fire_time(rx[k], a0[k], f, v, Pk[k] - Tk[k], tdet)
        kfire = int(np.argmin(tau))
        dtR = tau[kfire]
        fire = dtR <= tdet
        dt = dtR if fire else tdet
        if np.isinf(dt):
            raise LineNumericalError('Deadlock: no transition is enabled and no fluid level is moving. '
                                     'Quitting nrm method.', error_id='LINE:numerical:Deadlock')

        # tallies over the segment
        Ik = np.zeros(nR)
        for k in range(nR):
            if a0[k] > 0:
                Ik[k] = _spn_fluid_hazard_integral(rx[k], a0[k], f, v, dt)
        total_time += dt
        for ist, c, sl, rlist in pairs:
            tokens = float(np.sum(nvec[sl]))
            QN[ist, c] += tokens * dt
            UN[ist, c] += tokens * dt
            TN[ist, c] += float(np.sum(Ik[rlist])) if rlist else 0.0
        QF += f * dt + 0.5 * v * dt ** 2
        for q in range(nf):
            if v[q] == 0 and vin[q] < vout[q] and f[q] <= 0:
                OF[q] += vin[q] * dt
            else:
                OF[q] += vout[q] * dt
        Tk += Ik
        f = np.minimum(np.maximum(f + v * dt, 0.0), cap)

        if not fire:
            f[qdet] = fdet
            ndet += 1
            if dt <= 0:
                zero_run += 1
                if zero_run > 1000:
                    raise LineNumericalError(
                        'The fluid level of place %s keeps re-crossing a guard at the same instant: a guarded '
                        'flow drives its own level back across its own guard (a sliding mode), which a sample '
                        'path has no value for.' % sn.nodenames[fl.node[qdet]], error_id='LINE:numerical:Deadlock')
            else:
                zero_run = 0
            nvec, f = _spn_collapse_fluid(nvec, f, v, imm, cap, max_imm_steps, OF)
            if ndet > 1000 * max(samples, 1):
                raise LineNumericalError('More than 1000 guard or bound events per firing: the fluid levels '
                                         'chatter. Check the guards against the flows they gate.',
                                         error_id='LINE:numerical:Deadlock')
            continue
        zero_run = 0

        nvec = nvec + rx[kfire].Svec
        if has_place_caps:
            apply_place_caps(nvec, dep_slots[kfire])
        f = _spn_fluid_impulse(f, rx[kfire], cap, OF)
        nvec, f = _spn_collapse_fluid(nvec, f, v, imm, cap, max_imm_steps, OF)
        Pk[kfire] -= float(np.log(np.random.random()))
        n += 1

    if total_time > 0:
        QN /= total_time
        UN /= total_time
        TN /= total_time
        QF /= total_time
        OF /= total_time
    for q in range(nf):
        ist = fl.ist[q]
        QN[ist, :] = 0.0
        UN[ist, :] = 0.0
        TN[ist, :] = 0.0
        QN[ist, 0] = QF[q]
        UN[ist, 0] = QF[q] / cap[q] if np.isfinite(cap[q]) else QF[q]
        TN[ist, 0] = OF[q]
    for c in range(K):
        XN[c] = TN[int(sn.refstat[c]), c]
        for ist in range(M):
            RN[ist, c] = QN[ist, c] / TN[ist, c] if TN[ist, c] > 0 else 0.0
        if XN[c] > 0 and c < len(NK) and np.isfinite(NK[c]):
            CN[c] = NK[c] / XN[c]
    for arr in (QN, UN, RN, XN, TN, CN):
        np.nan_to_num(arr, copy=False, nan=0.0)

    ret = SolverSSAReturn()
    ret.Q = QN
    ret.U = UN
    ret.R = RN
    ret.T = TN
    ret.C = CN.reshape(1, K)
    ret.X = XN.reshape(1, K)
    from .imm_tput_balance import ssa_imm_tput_balance
    ssa_imm_tput_balance(sn, ret.Q, ret.R, ret.T, ret.C, ret.X)
    ret.A = _arvr_from_tput(sn, ret.T)
    ret.total_time = total_time
    ret.samples = n
    ret.timedOut = _wc.fired
    ret.method = 'nrm'
    return ret


def _spn_fluid_mark_mul(nvec, rx, smap, I, K):
    """The marking-dependent multipliers of the current marking.

    Returns (gk, fm): gk[k] the firing multiplier g(m) of reaction k, fm[k] the
    multiplier of each of its flows (None when none of them carries one). Each
    function reads the (I x K) marking matrix with only its declared token
    places filled in.
    """
    nR = len(rx)
    gk = np.ones(nR)
    fm = [None] * nR
    for k in range(nR):
        if rx[k].gdep is not None:
            gk[k] = float(rx[k].gdep(_spn_mark_mat(nvec, rx[k].gdep_read, smap, I, K)))
        for t, fun in enumerate(rx[k].flow_fun):
            if fun is None:
                continue
            if fm[k] is None:
                fm[k] = np.ones(len(rx[k].flow_q))
            fm[k][t] = float(fun(_spn_mark_mat(nvec, rx[k].flow_read[t], smap, I, K)))
    return gk, fm


def _spn_mark_mat(nvec, rows, smap, I, K):
    """The node-indexed marking matrix with the token counts of rows, zero elsewhere."""
    Mk = np.zeros((I, K))
    for p in rows:
        for c in range(K):
            Mk[p, c] = _class_pop(nvec, smap, p, c)
    return Mk


def _spn_fluid_resolve(nvec, f, rx, cap, fm=None):
    """The running servers of every timed mode and the slope of every level, solved together.

    A guard is read with the lookahead of the slope, and the slope sums the
    flows of the modes whose guards hold. Starting from the inclusive reading,
    the two are iterated to agreement; a pair that never agrees is a sliding mode.
    """
    nR = len(rx)
    nf = cap.shape[0]
    deg = np.array([min(_spn_en_degree(nvec, rx[k]), rx[k].nservers) for k in range(nR)])
    gok = np.array([_spn_guard_holds(rx[k], f, np.zeros(nf)) for k in range(nR)], dtype=bool)
    for _ in range(20):
        eff = deg * gok
        v, vin, vout = _spn_fluid_slope(f, eff, rx, cap, fm)
        gnew = np.array([_spn_guard_holds(rx[k], f, v) for k in range(nR)], dtype=bool)
        if np.array_equal(gnew, gok):
            return eff, v, vin, vout
        gok = gnew
    raise LineNumericalError('A guarded fluid flow switches its own guard on and off at the threshold (a sliding '
                             'mode), which a sample path has no value for.', error_id='LINE:numerical:Deadlock')


def _spn_fluid_slope(f, eff, rx, cap, fm=None):
    """The slope of every level: running inflows minus running outflows, each scaled by its marking multiplier fm,
    cut to zero where a bound stops it."""
    nf = cap.shape[0]
    vin = np.zeros(nf)
    vout = np.zeros(nf)
    for k in range(len(rx)):
        if eff[k] <= 0:
            continue
        fmk = fm[k] if fm is not None else None
        for t, (q, rate) in enumerate(zip(rx[k].flow_q, rx[k].flow_rate)):
            rt = rate * eff[k]
            if fmk is not None:
                rt *= fmk[t]
            if rt > 0:
                vin[q] += rt
            else:
                vout[q] -= rt
    v = vin - vout
    for q in range(nf):
        if (f[q] <= 0 and v[q] < 0) or (f[q] >= cap[q] and v[q] > 0):
            v[q] = 0.0
    return v, vin, vout


def _spn_guard_holds(rec, f, v) -> bool:
    """Every guard of a mode, inclusive, with the lookahead of the slope v at the threshold itself."""
    for q, sg, thr in zip(rec.guard_q, rec.guard_sgn, rec.guard_thr):
        tolf = 1e-12 * max(1.0, abs(thr))
        d = sg * (f[q] - thr)
        if d > tolf:
            continue
        if d >= -tolf and sg * v[q] >= 0:
            continue
        return False
    return True


def _spn_fluid_next_det(f, v, rx, imm, cap):
    """The first guard threshold or bound a moving level reaches: (time, fluid index, level there)."""
    tdet = np.inf
    qdet = 0
    fdet = 0.0
    for q in range(cap.shape[0]):
        if v[q] > 0 and np.isfinite(cap[q]):
            t = (cap[q] - f[q]) / v[q]
            if t < tdet:
                tdet, qdet, fdet = t, q, cap[q]
        elif v[q] < 0:
            t = f[q] / (-v[q])
            if t < tdet:
                tdet, qdet, fdet = t, q, 0.0
    for rec in list(rx) + list(imm):
        for q, thr in zip(rec.guard_q, rec.guard_thr):
            if v[q] == 0 or abs(f[q] - thr) <= 1e-12 * max(1.0, abs(thr)):
                continue
            t = (thr - f[q]) / v[q]
            if 0 < t < tdet:
                tdet, qdet, fdet = t, q, thr
    return max(tdet, 0.0), qdet, fdet


def _spn_fluid_dep(rec, f, v, t) -> float:
    """The level-dependent multiplier of a mode at time t into the segment."""
    h = 1.0
    for q, fun in zip(rec.fdep_q, rec.fdep_fun):
        h *= float(fun(max(0.0, f[q] + v[q] * t)))
    return h


def _spn_fluid_varying(rec, v) -> bool:
    return len(rec.fdep_q) > 0 and any(v[q] != 0 for q in rec.fdep_q)


def _spn_fluid_hazard_integral(rec, a0, f, v, dt) -> float:
    """The cumulative hazard of a mode over [0, dt] of the segment."""
    if dt <= 0:
        return 0.0
    if not _spn_fluid_varying(rec, v):
        return a0 * _spn_fluid_dep(rec, f, v, 0.0) * dt
    from scipy.integrate import quad
    val, _ = quad(lambda t: _spn_fluid_dep(rec, f, v, t), 0.0, dt, epsabs=1e-12, epsrel=1e-10, limit=200)
    return a0 * val


def _spn_fluid_fire_time(rec, a0, f, v, need, horizon) -> float:
    """When the cumulative hazard of a mode reaches need, or inf if not before horizon."""
    if not _spn_fluid_varying(rec, v):
        a = a0 * _spn_fluid_dep(rec, f, v, 0.0)
        return need / a if a > 0 else np.inf
    if np.isfinite(horizon):
        hi = horizon
        if _spn_fluid_hazard_integral(rec, a0, f, v, hi) < need:
            return np.inf
    else:
        a = max(a0 * _spn_fluid_dep(rec, f, v, 0.0), np.finfo(float).tiny)
        hi = need / a
        grow = 0
        while _spn_fluid_hazard_integral(rec, a0, f, v, hi) < need:
            hi *= 2.0
            grow += 1
            if grow > 200:
                return np.inf
    from scipy.optimize import brentq
    return float(brentq(lambda t: _spn_fluid_hazard_integral(rec, a0, f, v, t) - need, 0.0, hi,
                        xtol=1e-14, rtol=4 * np.finfo(float).eps))


def _spn_fluid_impulse(f, rec, cap, OF):
    """The impulses of a firing, each clipped at the bounds of its place; the part of a negative impulse that was
    there to remove is outflow (added to OF in place)."""
    if not rec.imp_q:
        return f
    f = f.copy()
    for q, d in zip(rec.imp_q, rec.imp_d):
        fnew = min(max(f[q] + d, 0.0), cap[q])
        if fnew < f[q]:
            OF[q] += f[q] - fnew
        f[q] = fnew
    return f


def _spn_collapse_fluid(nvec, f, v, imm, cap, maxsteps, OF):
    """_spn_collapse with the guards and impulses of the immediate modes: a guard is read with the lookahead of the
    slope the level had coming in. OF accumulates the outflow of negative impulses in place."""
    if not imm:
        return nvec, f
    steps = 0
    while True:
        enabled = [m for m in range(len(imm))
                   if _spn_en_degree(nvec, imm[m]) >= 1.0 and _spn_guard_holds(imm[m], f, v)]
        if not enabled:
            return nvec, f
        prios = np.array([imm[m].prio for m in enabled])
        top = [enabled[i] for i in range(len(enabled)) if prios[i] == prios.max()]
        if len(top) == 1:
            pick = top[0]
        else:
            pick = top[_spn_weighted_draw(np.array([imm[m].weight for m in top]))]
        nvec = nvec + imm[pick].Svec
        f = _spn_fluid_impulse(f, imm[pick], cap, OF)
        steps += 1
        if steps > maxsteps:
            raise LineNumericalError('Immediate-transition livelock: the vanishing-marking collapse did not reach '
                                     'a tangible marking.', error_id='LINE:numerical:Deadlock')


def _arvr_from_tput(sn, TN):
    """Best-effort arrival-rate matrix from throughput (mirrors basic SSA)."""
    from ...sn import sn_get_arvr_from_tput
    return sn_get_arvr_from_tput(sn, TN)


# =============================================================================
# State-space method (mirror of Solver_ssa_nrm_space)
# =============================================================================
def _buffer_hash_all(bufs) -> str:
    return '|'.join('%d:[%s]' % (ind, ','.join(str(x) for x in bufs[ind]))
                    for ind in range(len(bufs)))


def _svcph_hash_all(svcph) -> str:
    if svcph is None:
        return ''
    return '|'.join('%d:%s' % (ind, np.array2string(np.asarray(arr).flatten(), precision=0))
                    for ind, arr in enumerate(svcph) if arr is not None)


def _hash_state(nvec, bufs, svcph=None) -> str:
    # svcph must enter the state cache key: two states with identical populations/buffers but different in-service phases have different propensities.
    return (np.array2string(np.asarray(nvec).flatten(), precision=12) + '|'
            + _buffer_hash_all(bufs) + '|' + _svcph_hash_all(svcph))


def solver_ssa_nrm_space(sn, options: Optional[SolverSSAOptions] = None):
    """
    State-space variant: returns (pi, outspace, depRates) keyed on the aggregate
    state and the FCFS/LCFS buffer contents. Mirrors Solver_ssa_nrm_space.
    """
    if options is None:
        options = SolverSSAOptions()
    if options.seed and options.seed > 0:
        np.random.seed(options.seed)

    samples = options.samples
    R = sn.nclasses
    I = sn.nnodes
    _isslc_sp = np.asarray(sn.isslc).flatten() if sn.isslc is not None else np.zeros(R)
    # See solver_ssa_nrm: _build_nrm_problem populates the phase fields from
    # sn.proc, so they are restored once the run has finished.
    import copy as _copy
    _orig = {f: _copy.deepcopy(getattr(sn, f))
             for f in ('mu', 'phi', 'pie', 'proc', 'phasessz', 'phaseshift',
                       'phases')}
    try:
        with _timeutil.arm(_timeutil.budget_of(options)):
            return _solver_ssa_nrm_space_run(sn, options, samples, R, I, _isslc_sp)
    finally:
        for f, v in _orig.items():
            setattr(sn, f, v)


def _solver_ssa_nrm_space_run(sn, options, samples, R, I, _isslc_sp):
    """Body of :func:`solver_ssa_nrm_space`, with sn's phase fields populated."""
    (S, D, a, fromIdx, fromIR, nvec0, buffers0, mi, fcr, balk, is_renege, sig,
     is_retry, rr, smap, n_dep_only, is_phase, _is_poll, _poll_info,
     _is_poll_sw, _poll_sw_node, svcph0, bufph_node, is_buf_svc, dep_phase,
     phase_from, phase_to, is_cache_rx, _cache_hit_slot, _cache_miss_slot,
     _is_cache_node, _is_cache_read, _cache_retr_dest) = _build_nrm_problem(sn)
    # The aggregate-state variant (like Solver_ssa_nrm_space / solver_ssa_nrm_space.m) has no cache-access
    # step: firing a read reaction as a plain move would drop the hit/miss draw, so a cache is refused.
    if np.any(is_cache_rx):
        raise LineUnsupportedError("solver_ssa_nrm_space does not model Cache nodes; use solver_ssa_nrm.",
                                   error_id='LINE:unsupported:Structure')

    numReactions = S.shape[1]
    buffers = [deque(b) for b in buffers0]
    svcph = [(arr.copy() if arr is not None else None) for arr in svcph0]
    react_cache = {}

    Ak = np.array([a[i](nvec0, buffers, svcph) for i in range(numReactions)])
    nvec = nvec0.copy()
    react_cache[_hash_state(nvec, buffers, svcph)] = Ak.copy()
    Pk = -np.log(np.random.random(numReactions))
    Tk = np.zeros(numReactions)
    tau = (Pk - Tk) / np.where(Ak == 0, np.nan, Ak)
    tau[Ak == 0] = np.inf

    times = [0.0]
    states = []
    buffer_states = [[deque(b) for b in buffers]]
    # (step, node, class) of every BLOCKED firing, folded into a per-state count
    # once the unique-state map exists; see the depRates correction below.
    block_events = []

    routing = _build_routing(S)
    jsq_flags = _build_jsq_flags(sn, fromIR, routing)
    sq_k = _build_sq_k(sn, fromIR, routing)
    block = _Block(sn, R)

    n = 0
    from line_solver.api.io import console as _console
    _console.loop('drawing the sample path: %d samples requested', samples)
    _console_every = max(1, samples // 20)
    _wc = _WallClock(options)
    while n < samples:
        if _wc.expired(n):
            break
        if (n + 1) % _console_every == 0:
            _console.iter_line((n + 1) // _console_every,
                               'simulated %d of %d samples (%.0f%%), simulated time %.4g',
                               n + 1, samples, 100.0 * (n + 1) / samples, float(times[-1]))
        kfire = int(np.argmin(tau))
        dt = tau[kfire]
        if np.isinf(dt):
            raise LineInputError("Deadlock. Quitting nrm method.", error_id='LINE:input:Model')
        times.append(times[-1] + dt)

        src_row = fromIdx[kfire]
        dest_pos = _fire_reaction(kfire, nvec, S, routing, src_row, jsq_flags, R, fcr, fromIR, sq_k, balk, sig, buffers, mi, rr, smap, sn=sn, is_phase=is_phase, block=block)
        # A blocked firing changes nothing (see _Block): time still advances and
        # this reaction's clock is still redrawn below, but no branch may move a
        # job or a buffer, and the repeated state merges into its own unique row.
        blocked = dest_pos == _BLOCKED
        if blocked:
            dest_pos = -1
            block_events.append((n, fromIR[kfire][0], fromIR[kfire][1]))
        # Self-looping class re-enters the same node/class (see solver_ssa_nrm).
        if (not blocked and dest_pos < 0 and not is_renege[kfire] and not is_retry[kfire]
                and _isslc_sp[fromIR[kfire][1]]):
            dest_pos = src_row
        svc_changed = False
        if blocked:
            pass
        elif is_retry[kfire]:
            # A successful retry moves one orbiting job into the free server;
            # the population is unchanged, so only the orbit shrinks.
            _ind, _r = fromIR[kfire]
            for _b in range(len(buffers[_ind])):
                if buffers[_ind][_b] == _r + 1:
                    del buffers[_ind][_b]
                    break
        elif is_renege[kfire]:
            # reneging removes a waiting job (frees no server, promotes nothing); memoryless patience makes all waiting jobs of the class exchangeable.
            _ind, _r = fromIR[kfire]
            for _b in range(len(buffers[_ind])):
                if buffers[_ind][_b] == _r + 1:
                    del buffers[_ind][_b]
                    break
        elif is_phase[kfire] and bufph_node[fromIR[kfire][0]]:
            # A buffered-PH phase transition moves one in-service job between its
            # phases; the buffer is untouched and only svcph changes.
            _ind, _r = fromIR[kfire]
            svcph[_ind][_r, int(phase_from[kfire])] -= 1.0
            svcph[_ind][_r, int(phase_to[kfire])] += 1.0
            svc_changed = True
        else:
            # This variant reports no START/PREEMPT rates, so no tallies are kept.
            svc_changed = _update_buffers(kfire, nvec, buffers, fromIR, dest_pos, mi, R,
                                          sn, smap, svcph, bufph_node, is_buf_svc, dep_phase)

        Tk += Ak * dt
        # an svcph move sits outside the static stoichiometry (like a polling move), so it forces a full propensity refresh.
        refresh_set = range(numReactions) if svc_changed else D[kfire]
        for i in refresh_set:
            Ak[i] = a[i](nvec, buffers, svcph)
        Pk[kfire] -= np.log(np.random.random())

        react_cache[_hash_state(nvec, buffers, svcph)] = Ak.copy()
        states.append(nvec.copy())
        buffer_states.append([deque(b) for b in buffers])

        with np.errstate(divide='ignore', invalid='ignore'):
            tau = (Pk - Tk) / Ak
        tau[Ak == 0] = np.inf
        n += 1

    # Empirical state probabilities over unique (nvec, buffers) states
    dt_arr = np.diff(np.asarray(times))
    num_intervals = len(states)  # == samples
    all_states = [nvec0] + states  # aligned with times / buffer_states

    # Warmup discard (ssa_warmupfrac): the first floor(warmupfrac*samples)
    # sojourns enter no probability and no blocked-firing count.
    first = min(_nrm_warmup(options, samples), max(num_intervals - 1, 0))

    keys = []
    for i in range(num_intervals):
        keys.append(_hash_state(all_states[i], buffer_states[i]))

    uniq_index = {}
    outspace_rows = []
    outspace_buffers = []
    ic = np.zeros(num_intervals, dtype=int)
    for i in range(first, num_intervals):
        key = keys[i]
        if key not in uniq_index:
            uniq_index[key] = len(outspace_rows)
            outspace_rows.append(all_states[i])
            outspace_buffers.append(buffer_states[i])
        ic[i] = uniq_index[key]

    outspace = np.array(outspace_rows)
    time_accum = np.zeros(len(outspace_rows))
    for i in range(first, num_intervals):
        time_accum[ic[i]] += dt_arr[i]
    pi = time_accum / np.sum(time_accum)

    # depRates stays keyed by flat (node,class): phase-expanded departure reactions of one class sum back into that column; phase transitions excluded.
    num_states = outspace.shape[0]
    block_count_state = np.zeros((num_states, I * R))
    for _step, _ind, _r in block_events:
        if first <= _step < num_intervals:
            block_count_state[ic[_step], _ind * R + _r] += 1.0
    depRates = np.zeros((num_states, I * R))
    for st in range(num_states):
        a_state = react_cache.get(_hash_state(outspace[st], outspace_buffers[st]))
        if a_state is None:
            continue
        for j in range(n_dep_only):
            if is_phase[j]:
                continue
            ind, r = fromIR[j]
            depRates[st, ind * R + r] += a_state[j]
    # Net the BLOCKED firings out, state by state: the propensity counts a
    # departure the station never makes once its successor is full. Dividing the
    # count by the time spent in the state turns it into the rate to subtract,
    # which is what the integral form does in the other engine.
    if block.on:
        for st in range(num_states):
            if time_accum[st] <= 0.0:
                continue
            for col in range(I * R):
                if block_count_state[st, col] > 0.0:
                    depRates[st, col] -= block_count_state[st, col] / time_accum[st]

    # Phase-expanded slots are summed back per (node,class), so outspace is I*R wide like depRates and solver_ssa_nrm_space.m.
    if smap.expanded:
        outspace = np.column_stack([outspace[:, smap._cls_slice[ind][r]].sum(axis=1)
                                    for ind in range(I) for r in range(R)])

    return pi, outspace, depRates


def solver_ssa_nrm_space_metrics(sn, options: Optional[SolverSSAOptions] = None) -> SolverSSAReturn:
    """Mean metrics read off the simulated state space, as solver_ssa_analyzer_nrm.m does when
    options.config.state_space_gen is neither 'none' nor 'default': QN = pi*space, TN = pi*depRates,
    UN = TN/rate/peak at the PS/FCFS/LCFS stations and QN at INF/EXT, RN by Little's law."""
    with _timeutil.arm(_timeutil.budget_of(options)) as _tscope:
        pi, space, depRates = solver_ssa_nrm_space(sn, options)
    M, K = int(sn.nstations), int(sn.nclasses)
    stationToNode = np.asarray(sn.stationToNode).ravel().astype(int)
    S = np.asarray(sn.nservers, dtype=float).ravel()
    NK = np.asarray(sn.njobs, dtype=float).ravel()
    rates = np.asarray(sn.rates, dtype=float)
    QN, UN, RN, TN = (np.zeros((M, K)) for _ in range(4))
    XN, CN = np.zeros(K), np.zeros(K)
    for k in range(K):
        refnd = stationToNode[int(np.ravel(sn.refstat)[k])]
        XN[k] = pi @ depRates[:, refnd * K + k]

    def _scaled(field, ist):
        d = getattr(sn, field, None)
        if d is None:
            return False
        v = d.get(ist) if isinstance(d, dict) else (d[ist] if ist < len(d) else None)
        return v is not None and not (hasattr(v, '__len__') and len(v) == 0)

    with np.errstate(divide='ignore', invalid='ignore'):
        for ist in range(M):
            ind = stationToNode[ist]
            for k in range(K):
                TN[ist, k] = pi @ depRates[:, ind * K + k]
                QN[ist, k] = pi @ space[:, ind * K + k]
            sched = sn.sched[ist]
            if sched in (SchedStrategy.INF, SchedStrategy.EXT):
                UN[ist, :] = QN[ist, :]
            elif sched in (SchedStrategy.PS, SchedStrategy.FCFS, SchedStrategy.LCFS):
                isCd, isJd = _scaled('cdscaling', ist), _scaled('jdscaling', ist)
                for k in range(K):
                    ph = sn.proc[ist][k] if sn.proc is not None else None
                    if ph is None or (hasattr(ph, '__len__') and len(ph) == 0):
                        continue
                    if isCd or isJd:
                        # Util = T*S/peak, effective peak = product of the declared class- and joint-dependence peaks
                        sdiv = 1.0
                        if isCd:
                            sdiv *= float(np.asarray(sn.cdscalingpeak)[ist, k])
                        if isJd:
                            sdiv *= float(np.asarray(sn.jdscalingpeak)[ist, k])
                    else:
                        sdiv = S[ist]
                    UN[ist, k] = TN[ist, k] / rates[ist, k] / sdiv if sdiv > 0 else 0.0
        for k in range(K):
            for ist in range(M):
                RN[ist, k] = QN[ist, k] / TN[ist, k] if TN[ist, k] > 0 else 0.0
            CN[k] = NK[k] / XN[k]
    for arr in (QN, UN, RN, XN, TN, CN):
        np.nan_to_num(arr, copy=False, nan=0.0)

    ret = SolverSSAReturn()
    ret.Q, ret.U, ret.R, ret.T = QN, UN, RN, TN
    ret.C = CN.reshape(1, K)
    ret.X = XN.reshape(1, K)
    # TN at Immediate stations from flow balance before ArvR is derived from it
    from .imm_tput_balance import ssa_imm_tput_balance
    ssa_imm_tput_balance(sn, ret.Q, ret.R, ret.T, ret.C, ret.X)
    ret.A = _arvr_from_tput(sn, ret.T)
    ret.samples = int(options.samples) if options is not None else 0
    ret.method = 'nrm'
    # the sampling loop stopped on options.timeout: the space and rates are interim
    ret.timedOut = _tscope.tripped
    return ret


def solver_ssa_nrm_dispatch(sn, options: Optional[SolverSSAOptions] = None) -> SolverSSAReturn:
    """The NRM engine, or its state-space variant when options.config.state_space_gen asks for one."""
    ssg = str(getattr(options, 'state_space_gen', 'default') or 'default')
    if ssg in ('none', 'default'):
        return solver_ssa_nrm(sn, options)
    # A stochastic Petri net has no queueing state vector for the tabulating
    # runner to record (it would read Places and Transitions as routed queueing
    # nodes and leave an open net's fed Place empty), so it runs the SPN runner
    # of solver_ssa_nrm under every state_space_gen, as MATLAB
    # solver_ssa_analyzer_nrm and the C++ analyzer do.
    if any(sn.nodetype[i] == NodeType.TRANSITION for i in range(sn.nnodes)):
        return solver_ssa_nrm(sn, options)
    # The true-BAS held jobs (_Bas) and the servers held for a REPLY (_Rep) are
    # counters beside the state vector, which the tabulating runner does not
    # record, so such a model runs the counting NRM under every state_space_gen.
    if _bas_declared(sn) or not _reply_nrm_ok(sn):
        return solver_ssa_nrm(sn, options)
    return solver_ssa_nrm_space_metrics(sn, options)


__all__ = [
    'IndexedMinHeap',
    'solver_ssa_nrm',
    'solver_ssa_nrm_dispatch',
    'solver_ssa_nrm_space',
    'solver_ssa_nrm_space_metrics',
    'ssa_fluid_refusal',
]

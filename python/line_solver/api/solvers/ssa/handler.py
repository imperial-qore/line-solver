"""
SSA Solver handler.

Native Python SSA (Stochastic Simulation Algorithm) entry point. The simulation
core lives in :mod:`line_solver.api.solvers.ssa.serial`, an afterEvent/sync-action
Gillespie engine that mirrors MATLAB ``solver_ssa.m`` and drives the same
``State.afterEvent`` machinery as the CTMC solver (full parity across
disciplines, including order-/phase-dependent state, PAS, and SPN). This module
keeps the public result/options dataclasses and the method dispatcher; the
``solver_ssa_basic``/``solver_ssa_with_cache``/``solver_ssa_parallel`` names are
retained as thin delegators to the unified engine.
"""

import warnings
import numpy as np
from dataclasses import dataclass
from typing import Any, Optional, Dict, List, Tuple

from ...sn import NetworkStruct, NodeType


@dataclass
class SolverSSAOptions:
    """Options for SSA solver."""
    method: str = 'default'
    tol: float = 1e-6
    verbose: bool = False
    samples: int = 10000          # Number of simulated events (fired transitions), one state sample per event
    warmupfrac: Optional[float] = None  # Warmup discard: drop the first floor(warmupfrac*samples) events from the steady-state tallies; None resolves in ssa_warmupfrac
    timespan: Tuple[float, float] = (0.0, float('inf'))
    seed: int = 0                 # Random seed for reproducibility
    cutoff: float = np.inf        # Open-class truncation (inf = no truncation)
    confidence_level: float = 0.95
    record_events: bool = False
    record_syspath: bool = False  # Record the raw per-step system trajectory (sampleSys)
    timeout: float = float('inf')  # Wall-clock time budget in seconds (inf = no budget)
    nreplicas: Optional[int] = None  # options.config.nreplicas: replications of the parallel method (None = 8)
    state_space_gen: str = 'default'  # options.config.state_space_gen: 'full' reads metrics off the simulated state space (NRM)
    timestep: Optional[float] = None  # options.timestep: fixed step h of the 'tstep' method (None = default rule)
    confint: Any = False          # options.confint: batch-means confidence intervals (True = 95%, or a level in (0, 1))


@dataclass
class SolverSSAReturn:
    """Result of the SSA solver handler (M x K metric matrices)."""
    Q: Optional[np.ndarray] = None
    U: Optional[np.ndarray] = None
    R: Optional[np.ndarray] = None
    T: Optional[np.ndarray] = None
    A: Optional[np.ndarray] = None
    C: Optional[np.ndarray] = None
    X: Optional[np.ndarray] = None
    Q_ci: Optional[np.ndarray] = None
    U_ci: Optional[np.ndarray] = None
    R_ci: Optional[np.ndarray] = None
    T_ci: Optional[np.ndarray] = None
    total_time: float = 0.0
    runtime: float = 0.0
    method: str = "default"
    samples: int = 0
    event_log: Optional[List] = None
    state_log: Optional[List] = None
    # Derived START/PREEMPT rates [stations x classes]: how often per unit time
    # a class-r service starts at station i, and how often a class-r job in
    # service is pushed back into the buffer there. Annotations on transitions
    # the engine already fires, so they add no getAvgTable column.
    startRate: Optional[np.ndarray] = None
    preemptRate: Optional[np.ndarray] = None
    # (time, station, class, kind) rows of the sampled path, kind 0 = START and
    # 1 = PREEMPT. sn.sync carries no derived tag, so a trace can only report
    # them from here.
    tag_log: Optional[List] = None
    # The RAW system trajectory when options.record_syspath was set:
    # [t, block_1, ..., block_nstateful] in the contract of MATLAB
    # solver_ssa's tranSysState. None when the run did not record one.
    tranSysState: Optional[List] = None
    # The simulation's own occupancy measure: uniqStates[s] is a visited state as
    # a tuple of per-stateful raw rows, and pi[s] the fraction of time it held.
    # The getProb* getters read these; anything fitted to the means instead would
    # report a distribution the run never observed.
    uniqStates: Optional[List] = None
    pi: Optional[np.ndarray] = None
    timedOut: bool = False
    # Per-batch estimates of the engine that ran, dict of (B, M, K) arrays 'Q', 'U', 'T', 'R': the
    # input of the batch-means intervals (ssa_batch_ci). None when the engine kept no batches
    # (parallel replications, the state-space NRM, a Petri net, or a path too short).
    batch_stats: Optional[Dict] = None
    # Batch-means confidence half-widths (M x K), None unless options.confint asked for them
    # and the engine kept batches.
    QNCI: Optional[np.ndarray] = None
    UNCI: Optional[np.ndarray] = None
    RNCI: Optional[np.ndarray] = None
    TNCI: Optional[np.ndarray] = None
    ANCI: Optional[np.ndarray] = None
    WNCI: Optional[np.ndarray] = None


def _has_cache_nodes(sn: NetworkStruct) -> bool:
    """Check if the network has any cache nodes."""
    if not hasattr(sn, 'nodetype') or sn.nodetype is None:
        return False
    return any(nt == NodeType.CACHE for nt in sn.nodetype)


# ---------------------------------------------------------------------------
# Public engine entry points (thin delegators to the afterEvent serial engine).
# Cache and SPN models are handled natively by the unified engine, so no
# separate cache/aggregate code path is required.
# ---------------------------------------------------------------------------

def solver_ssa_basic(sn, options=None, model=None) -> SolverSSAReturn:
    """Serial afterEvent Gillespie simulation."""
    from .serial import solver_ssa_run
    if options is None:
        options = SolverSSAOptions()
    return solver_ssa_run(sn, options, method='serial')


def solver_ssa_with_cache(sn, options=None, model=None) -> SolverSSAReturn:
    """Cache networks are simulated by the same engine (afterEventCache)."""
    return solver_ssa_basic(sn, options, model)


def solver_ssa_parallel(sn, options=None) -> SolverSSAReturn:
    """Average several seeded serial replicas."""
    from .serial import solver_ssa_parallel as _parallel
    if options is None:
        options = SolverSSAOptions()
    return _parallel(sn, options)


def ssa_warmupfrac(sn, options) -> float:
    """Effective warmup (initial-transient) discard fraction of an SSA run.

    An explicit ``options.warmupfrac`` is honoured as given, 0 included, clamped
    to [0, 0.99]. When it is unset (None) the rule is the same in all four
    codebases (MATLAB ``ssa_warmupfrac.m``): a STEADY-STATE run (infinite
    ``options.timespan`` end) of a model with at least one OPEN class drops the
    first 20% of its samples, the LDES default, and any other run drops none.
    An open model starts EMPTY, far from its stationary load, so the empty start
    biases QN low on a heavily loaded queue at the default sample budget. A
    closed model starts at a feasible state of its fixed population and keeps
    every sample. A transient run and a sample path (``record_events`` /
    ``record_syspath``) keep every sample, since the initial transient is what
    they are asked for.
    """
    wf = getattr(options, 'warmupfrac', None)
    if wf is not None:
        return min(max(float(wf), 0.0), 0.99)
    if getattr(options, 'record_events', False) or getattr(options, 'record_syspath', False):
        return 0.0
    ts = getattr(options, 'timespan', None)
    steady = ts is None or len(ts) == 0 or not np.isfinite(float(ts[-1]))
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if steady and njobs.size > 0 and np.any(np.isinf(njobs)):
        return 0.2
    return 0.0


def solver_ssa(
    sn: NetworkStruct,
    options: Optional[SolverSSAOptions] = None,
    model=None,
) -> SolverSSAReturn:
    """Main SSA entry point: runs the engine ``options.method`` selects, then takes TN at
    the Immediate stations from flow balance (ssa_imm_tput_balance, as MATLAB
    solver_ssa_analyzer does after every engine)."""
    ret = _solver_ssa_engines(sn, options, model)
    if ret is not None and ret.T is not None and ret.X is not None:
        from .imm_tput_balance import ssa_imm_tput_balance
        ssa_imm_tput_balance(sn, ret.Q, ret.R, ret.T, ret.C, ret.X, ret.A)
    _ssa_confint(sn, options, ret)
    return ret


def _ssa_confint(sn, options, ret) -> None:
    """Batch-means half-widths from the batches the engine kept (MATLAB ssa_confint).

    When an interval was asked for and the engine kept no batches (the parallel
    replications, the state-space NRM variant, a Petri net under NRM, or a path too short
    for 20 batches of 10 events), say so instead of reporting none silently or a width of
    zero. The tstep engine has no sample path at all and says nothing, as in MATLAB.
    """
    from ....solvers.base import parse_confint
    enabled, level = parse_confint(getattr(options, 'confint', False))
    if not enabled or ret is None:
        return
    if str(getattr(ret, 'method', '')).lower() == 'tstep':
        return
    from .batch_ci import ssa_batch_ci
    cis = ssa_batch_ci(ret.batch_stats, level, sn)
    if cis[0] is None:
        from ...io.logging import line_warning
        line_warning('solver_ssa_analyzer',
                     "No confidence interval: the %s run kept no batch means (see ssa_batch_ci); "
                     "rerun with method='serial' or 'nrm' and more samples.", getattr(ret, 'method', 'ssa'))
        return
    ret.QNCI, ret.UNCI, ret.RNCI, ret.TNCI, ret.ANCI, ret.WNCI = cis
    ret.Q_ci, ret.U_ci, ret.R_ci, ret.T_ci = ret.QNCI, ret.UNCI, ret.RNCI, ret.TNCI


def _solver_ssa_engines(
    sn: NetworkStruct,
    options: Optional[SolverSSAOptions] = None,
    model=None,
) -> SolverSSAReturn:
    """SSA engine dispatcher. Routes by ``options.method``.

    - ``default`` / ``serial`` / ``ssa`` -> afterEvent serial engine
    - ``parallel`` / ``para`` / ``pana`` -> seeded serial replicas (NRM when eligible)
    - ``nrm``                            -> dedicated next-reaction method
                                            (falls back to serial if unsupported)
    - ``tstep``                          -> fixed-increment time-stepped
                                            approximation (WanSH23), no fallback
    """
    if options is None:
        options = SolverSSAOptions()
    # shared with SolverCTMC (MATLAB solver_ssa.m): both drive the same afterEvent machinery
    from ..ctmc.state_supports import solver_ctmc_state_supports
    from line_solver.api.io.errors import LineUnsupportedError
    ok, why = solver_ctmc_state_supports(sn, 'SolverSSA')
    if not ok:
        raise LineUnsupportedError(why, error_id='LINE:unsupported:Structure')
    method = (options.method or 'default').lower()

    # Resolve the warmup discard once, so every engine below (NRM and its
    # variants, serial, parallel replications) reads the same fraction.
    import dataclasses as _dc
    _wf = ssa_warmupfrac(sn, options)
    if _dc.is_dataclass(options):
        options = _dc.replace(options, warmupfrac=_wf)
    else:
        options.warmupfrac = _wf

    # Fixed-increment time-stepped approximation (WanSH23): its own engine, no
    # sample path and no fallback; ssa_tstep_refusal is enforced inside it.
    if method in ('tstep', 'ssa.tstep'):
        from .tstep import solver_ssa_tstep
        return solver_ssa_tstep(sn, options)

    # A FLUID PETRI NET HAS ONE ENGINE, the NRM Petri runner (ssa_fluid_refusal), so it is sent there under every
    # method that can reach it and refused by name under the rest, before any arm below can pick the serial engine.
    from ...sn.fluid_places import sn_has_fluid_places
    if sn_has_fluid_places(sn):
        from .nrm import ssa_fluid_refusal, solver_ssa_nrm
        fl_ok, fl_why = ssa_fluid_refusal(sn, method[4:] if method.startswith('ssa.') else method)
        if not fl_ok:
            raise LineUnsupportedError(fl_why, error_id='LINE:unsupported:Structure')
        return solver_ssa_nrm(sn, options)

    # see _kb/06-solver-catalog.md (SSA main section) -- record_events is serial-only
    if getattr(options, 'record_events', False):
        return solver_ssa_basic(sn, options, model)

    if method in ('parallel', 'para', 'pana', 'ssa.parallel'):
        # 'pana' is a third spelling of 'parallel', as in MATLAB solver_ssa_analyzer
        # (case {'para','pana','parallel'}), the JAR and C++; it is NOT the PANACEA
        # expansion of SolverNC. NRM-eligible model runs on the fast single-run NRM
        # rather than replicated serial.
        from .nrm import solver_ssa_nrm_dispatch, _nrm_eligible
        if _nrm_eligible(sn):
            return solver_ssa_nrm_dispatch(sn, options)
        return solver_ssa_parallel(sn, options)
    if method == 'nrm':
        from .nrm import (solver_ssa_nrm_dispatch, _ALLOWED_SCHED, _fcr_nrm_ok,
                          _impatience_nrm_ok, _phase_nrm_ok,
                          _cache_nrm_ok, _gd_nrm_ok, _sdr_nrm_ok)
        # A marking-dependent firing rate is SERVED under an explicit 'nrm': the
        # SPN run loop multiplies each mode's propensity by g(input-place
        # marking) at every refresh (rec.gdep). 'default' and 'parallel' keep
        # preferring the serial engine for it (_nrm_eligible).
        try:
            supported = all(
                (sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]) in _ALLOWED_SCHED
                for ist in range(sn.nstations))
        except (KeyError, IndexError, TypeError):  # no scheduling entry for a station: not NRM-eligible
            supported = False
        # see _kb/06-solver-catalog.md (SSA: "NRM engine now supports FCR directly")
        if supported and not _fcr_nrm_ok(sn):
            supported = False
        # QUEUE_LENGTH balking and memoryless reneging only
        if supported and not _impatience_nrm_ok(sn):
            supported = False
        # see _kb/06-solver-catalog.md (SSA main section) -- NRM phase expansion scope
        if supported and not _phase_nrm_ok(sn):
            supported = False
        # Cache nodes are simulated natively (immediate read -> hit/miss class
        # switch); only the retrieval (delayed-hit) system still needs serial.
        if supported and not _cache_nrm_ok(sn):
            supported = False
        # A global (Whittle) dependence reads the whole population matrix, which
        # the per-station propensity closures do not receive.
        if supported and not _gd_nrm_ok(sn):
            supported = False
        # A synchronous call holds the caller's server until its REPLY returns; the
        # NRM carries the hold as a per-(caller, calling class) counter (nrm._Rep).
        # State-dependent routing draws from sn.rtfun, which only the serial engine evaluates.
        if supported and not _sdr_nrm_ok(sn):
            supported = False
        # Non-persistent retrial customers and orbital search have no reaction form.
        from .nrm import _orbitext_nrm_ok
        if supported and not _orbitext_nrm_ok(sn):
            supported = False
        # True BAS holds a refused job at the blocking station; the NRM carries it
        # as a held-job counter per (station, target) (nrm._Bas), except at an
        # order-independent (PAS) blocking station, which keeps no waiting buffer.
        from .nrm import _bas_nrm_ok
        if supported and not _bas_nrm_ok(sn):
            warnings.warn("NRM cannot read the in-service count of a PAS true-BAS station; falling back to the serial method.")
            supported = False
        if supported:
            return solver_ssa_nrm_dispatch(sn, options)
        return solver_ssa_basic(sn, options, model)
    if method == 'default':
        # see _kb/06-solver-catalog.md (SSA main section) -- NRM eligibility scope
        from .nrm import solver_ssa_nrm_dispatch, _nrm_eligible
        if _nrm_eligible(sn):
            return solver_ssa_nrm_dispatch(sn, options)
    if method not in ('default', 'serial', 'ssa') and getattr(options, 'verbose', False):
        print(f"Warning: Unknown SSA method '{method}'. Using serial.")
    return solver_ssa_basic(sn, options, model)


__all__ = [
    'solver_ssa',
    'ssa_warmupfrac',
    'solver_ssa_basic',
    'solver_ssa_parallel',
    'solver_ssa_with_cache',
    'SolverSSAReturn',
    'SolverSSAOptions',
    '_has_cache_nodes',
]

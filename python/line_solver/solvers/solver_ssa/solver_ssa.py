"""
Native Python implementation of SSA (Stochastic Simulation Algorithm) solver.

This implementation uses pure Python/NumPy for stochastic simulation of queueing
networks.
"""

import math
import os
import numpy as np
import pandas as pd
import sys
from typing import Optional, Dict, Any, List, Tuple
from dataclasses import dataclass, field, fields as dataclass_fields
from ...constants import default_verbose

from ...api.sn.transforms import sn_get_residt_from_respt
from ...api.sn.getters import sn_get_arvr_from_tput
from ...api.sn.network_struct import NodeType
from ..fjtag_transform import FJTagTransformMixin
from ..config_validate import validate_options
from ...api.io.logging import line_warning
from ...api.io.logging import line_debug
from ...constants import GlobalConstants
from ..base import NetworkSolver, avg_table_drop_empty_rows, method_label, method_type
from ...indexed_table import IndexedTable


from .._solver_base import OptionsDict  # noqa: E402  (one definition, shared)
from line_solver.api.io.errors import LineInputError, LineUnsupportedError, LineUnsupportedValueError


@dataclass
class SampleEvent:
    """A single event in a sample path (SolverSSA, SolverLDES).

    `event` is the EventType NAME ('ARV', 'DEP', 'PHASE', 'START', 'PREEMPT',
    'DROP'). Since 2026-11-14 EventType's values are the MATLAB / LDES wire /
    JAR codes (ARV=1, DEP=2, ..., DROP=17), so `event_type.value` is the same
    integer in every codebase; the name stays the stored form.
    """
    t: float          # Event time
    node: int         # Node index (1-based, matching MATLAB convention)
    class_idx: int    # Class index (1-based, matching MATLAB convention)
    event: str        # EventType name
    job: int = -1     # Job id, -1 when the engine does not track it (MATLAB Event.job)
    phase: int = 0    # Phase the event leads to, 1-based; 0 when not applicable

    @property
    def event_type(self):
        from ...constants import EventType
        return EventType[self.event]


@dataclass
class SamplePath:
    """Sample path from SSA simulation, matching MATLAB sampleNodeState."""
    handle: Any = None          # Reference to sampled node
    t: Optional[np.ndarray] = None      # Event times
    state: Optional[np.ndarray] = None  # States at event times
    event: Optional[List] = field(default_factory=list)  # List of SampleEvent
    isaggregate: bool = False

    # Key access too, so code written against the former JMT dict (sp['t']) and the MATLAB struct (sp.t) both read it.
    def __getitem__(self, key):
        if key not in self.keys():
            raise KeyError(key)
        return getattr(self, key)

    def __contains__(self, key):
        return key in self.keys()

    def get(self, key, default=None):
        return getattr(self, key) if key in self.keys() else default

    def keys(self):
        return ('handle', 't', 'state', 'event', 'isaggregate')


def sample_node_index0(node) -> int:
    """The 0-based node index of a `sample`/`sampleAggr` node argument.

    An int is the 1-based node index (MATLAB `node.index`, and what the java and
    cpp dispatch paths of SolverSSA already read); a node object answers for
    itself. Shared by SolverSSA and SolverLDES so the two read the same argument
    the same way.
    """
    if isinstance(node, (int, np.integer)):
        return int(node) - 1
    for attr in ('get_index0', 'getIndex0'):
        v = getattr(node, attr, None)
        if v is not None:
            return int(v() if callable(v) else v)
    for attr in ('get_index', 'getIndex', 'index'):
        v = getattr(node, attr, None)
        if v is not None:
            return int(v() if callable(v) else v) - 1
    raise TypeError("sample: cannot resolve a node index from %r" % (node,))


@dataclass
class SolverSSAOptions:
    """Options for the native SSA solver."""
    method: str = 'default'
    tol: float = 1e-4
    timespan: tuple = (0.0, float('inf'))
    samples: int = 10000  # Deprecated alias of events: fired transitions to simulate
    events: Optional[int] = None  # DES event budget; overrides samples when set
    warmupfrac: Optional[float] = None  # Warmup discard fraction; None = 0.2 on a steady-state run of an open model, else 0 (ssa_warmupfrac)
    seed: int = 0
    cutoff: float = np.inf  # Match MATLAB default: infinity means no truncation
    confidence_level: float = 0.95
    confint: Any = False  # options.confint: batch-means confidence intervals (True = 95%, or a level in (0, 1))
    verbose: bool = field(default_factory=default_verbose)
    keep: bool = False  # Keep intermediate data (for compatibility)
    record_events: bool = False  # Record per-event log for sample paths
    record_syspath: bool = False  # Record the raw system trajectory (sampleSys)
    timeout: float = float('inf')  # Wall-clock time budget in seconds (inf = no budget)
    timestep: Optional[float] = None  # Fixed step h of method 'tstep' (None = min(0.1, 1/sqrt(c ln c))/mumax)
    # Per-method knobs, the twin of MATLAB options.config; 'nreplicas' sizes the parallel method's
    # replications. Validated against doc/line-config.schema.json at construction.
    config: Dict[str, Any] = field(default_factory=dict)
    lang: str = field(default_factory=lambda: os.environ.get('LINE_SOLVER_LANG', 'python'))  # env LINE_SOLVER_LANG overrides; 'python' (native), 'java' (jline.jar via JSON) or 'cpp' (line-cli via JSON)
    # Arithmetic backend, lang='cpp' ONLY: 'double' (default), 'exact' or
    # 'real:<digits>'. Meaningless for the other langs, which are IEEE double
    # throughout, so line-cli is invoked without --arith unless the caller sets it.
    # A C++ sample path is drawn from exponential clocks, so only double is served.
    arith: Optional[str] = None


class SolverSSA(FJTagTransformMixin, NetworkSolver):
    """
    Native Python SSA (Stochastic Simulation Algorithm) solver.

    This solver analyzes queueing networks through discrete-event simulation
    using Gillespie's algorithm in pure Python/NumPy.

    Supported methods:
        - 'default': Serial Gillespie simulation
        - 'serial': Same as default
        - 'ssa': Same as default

    Args:
        model: Network model (Python wrapper or native structure)
        method: Solution method (default: 'default')
        **kwargs: Additional solver options
    """

    @staticmethod
    def _adopt_options(src, kwargs, dict_like):
        """Carry every SolverSSAOptions field across from an options object.

        Forwarding a hand-picked subset silently pins the rest to their
        defaults, so SolverSSA(model, opts) with opts.samples = 2e6 would run
        the default 10000 samples and merely look converged. Enumerating the
        dataclass fields keeps the two in step as fields are added. Fields the
        source does not carry are left alone, and names outside
        SolverSSAOptions are ignored, so a generic SolverOptions with a wider
        surface does not break the constructor below.
        """
        for f in dataclass_fields(SolverSSAOptions):
            if f.name == 'method':
                continue  # resolved by the caller, which also lowercases it
            if dict_like:
                if f.name in src:
                    kwargs.setdefault(f.name, src[f.name])
            elif hasattr(src, f.name):
                kwargs.setdefault(f.name, getattr(src, f.name))

    def __init__(self, model, method_or_options=None, **kwargs):
        from ...lal.builder import Composition
        self._lal_composition = isinstance(model, Composition)
        self._lal_signature = None
        self.model = model
        self._result = None
        self._sn = None

        # see _kb/09-ldes-and-cache.md (Warm start) for initFromSolver contract
        init_solver = None
        if method_or_options is not None and hasattr(method_or_options, 'getAvgQLen'):
            init_solver = method_or_options
            method_or_options = None

        # Handle options passed as second argument (MATLAB-style)
        if method_or_options is None:
            self.method = str(kwargs.get('method', 'default')).lower()
        elif isinstance(method_or_options, str):
            self.method = method_or_options.lower()
        elif hasattr(method_or_options, 'get'):
            # Dict-like options object
            self.method = method_or_options.get('method', 'default')
            self._adopt_options(method_or_options, kwargs, dict_like=True)
        elif hasattr(method_or_options, 'method'):
            # SolverOptions-like object
            self.method = getattr(method_or_options, 'method', 'default')
            self._adopt_options(method_or_options, kwargs, dict_like=False)
        else:
            self.method = 'default'

        # Remove 'method' from kwargs if present to avoid duplicate argument
        kwargs.pop('method', None)
        self.options = SolverSSAOptions(method=self.method, **kwargs)
        if self.options.config is None:
            self.options.config = {}
        validate_options(self.options, 'SSA')
        from ..base import parse_confint
        parse_confint(self.options.confint)  # validates: a bool or a level in (0, 1)

        # options.events (DES event budget) overrides options.samples when set;
        # samples remains accepted as a deprecated alias for the event budget.
        if self.options.events:
            self.options.samples = int(self.options.events)

        if self._lal_composition:
            if init_solver is not None:
                raise LineUnsupportedError('LAL SSA does not support solver warm starts.',
                                           error_id='LINE:unsupported:Option')
            return

        # Extract network structure
        self._extract_network_params()

        if init_solver is not None:
            self.initFromSolver(init_solver)

    def _lal_cache_key(self, snapshot):
        return (repr(snapshot), bool(getattr(self.model, 'source_truncated', False)),
                repr(self.options))

    def _ensureAvgResults(self):
        if self._lal_composition:
            if self._result is None or self._lal_signature != self._lal_cache_key(self.model._model()):
                self.runAnalyzer()
            return
        return super()._ensureAvgResults()

    def reset(self):
        if self._lal_composition:
            self._result = None
            self._lal_signature = None
            return self
        return super().reset()

    def _require_network_metrics(self, caller):
        if self._lal_composition:
            raise LineUnsupportedError(f'{caller} requires queueing-network station and class metrics; '
                                       'use the LAL state and action tables.', error_id='LINE:unsupported:Metric')

    def _require_network_states(self, caller):
        # A per-station or system state probability reads the state set on the
        # LINE stations (sn.stationToStateful, setState); a LAL composition has
        # neither, as SolverCTMC._assert_phasetype_states refuses for it too.
        if self._lal_composition:
            raise LineUnsupportedError(f'{caller} requires network-specific state mappings; '
                                       'use the LAL state table (getAvgTable) for a LAL composition.',
                                       error_id='LINE:unsupported:Metric')

    def _require_network_model(self, caller):
        # A getter that reads chains, nodes or the transient station metrics
        # of a LINE Network has no counterpart in a composition written in LAL,
        # whose SSA reports the time-averaged state and action tables only.
        if self._lal_composition:
            raise LineUnsupportedError(f'{caller} requires a LINE Network model; SolverSSA on a LAL composition '
                                       'reports the state and action tables (getAvgTable, getActTable).',
                                       error_id='LINE:unsupported:Language')

    def getAvg(self):
        self._require_network_metrics('getAvg')
        return super().getAvg()

    def getActTable(self):
        if not self._lal_composition:
            raise LineUnsupportedError('getActTable requires a LAL composition.', error_id='LINE:unsupported:Model')
        self._ensureAvgResults()
        return self._result.action_table.copy()

    get_act_table = getActTable
    act_table = getActTable
    GetActTable = getActTable
    getActT = getActTable
    actT = getActTable
    getActionTable = getActTable

    def getAvgAct(self, *action, mode=None):
        """Throughput estimate of one LAL action (named as in SolverCTMC.getAvgAct)."""
        from ...lal.tables import act_value
        return act_value(self.model, self.getActTable(), *action, mode=mode)

    def getActAvg(self, actions):
        """Throughput estimates of several actions, each named as in ``getAvgAct``."""
        return [self.getAvgAct(*(a if isinstance(a, tuple) else (a,))) for a in actions]

    get_avg_act = getAvgAct
    get_act_avg = getActAvg

    def getAvgReward(self):
        """Estimates of the rewards declared with ``Composition.setReward``: ``(R, names)``."""
        if not self._lal_composition:
            raise LineUnsupportedError('SolverSSA.getAvgReward evaluates LAL composition rewards; for a Network '
                                       'use the reward of the CTMC solver.', error_id='LINE:unsupported:Metric')
        self._ensureAvgResults()
        rewards = self._result.rewards or {}
        names = list(rewards)
        return np.array([rewards[n] for n in names]), names

    def getTranReward(self, rewardName=None, times=None, **kwargs):
        """Pointwise reward estimates; each time includes full uncertainty metadata."""
        from ...api.solvers.ssa.mlmc import estimate, network_problem
        if self.options.method != 'mlmc':
            raise ValueError('getTranReward requires SSA method mlmc')
        if self.options.lang != 'python':
            raise LineUnsupportedError("lang='%s' cannot serve SolverSSA.getTranReward: MLMC reward callbacks require the native API" % self.options.lang, error_id='LINE:unsupported:Lang')
        if len(self.options.timespan) != 2 or self.options.timespan[0] != 0:
            raise ValueError('MLMC requires timespan (0,T)')
        times = [self.options.timespan[1]] if times is None else np.atleast_1d(times)
        if len(times) == 0:
            raise ValueError('MLMC observation times must be nonempty')
        problem, names = network_problem(self.model, rewardName)
        if not names:
            raise ValueError('Define rewards with model.setReward first')
        controls = dict(kwargs, seed=self.options.seed)
        results = []
        for time in times:
            result = estimate(problem, float(time), **controls)
            result.update(names=names, method=self.options.method)
            results.append(result)
        return results

    get_tran_reward = getTranReward

    def getName(self) -> str:
        """Get the name of this solver."""
        return "SSA"

    get_name = getName

    def _extract_network_params(self):
        """Extract parameters from the model."""
        model = self.model

        # Priority 1: Native model with _sn
        if hasattr(model, '_sn') and model._sn is not None:
            self._sn = model._sn
            return

        # Priority 2: Native model with refresh_struct
        if hasattr(model, 'refresh_struct'):
            model.refresh_struct()
            if hasattr(model, '_sn'):
                self._sn = model._sn
                return

        # Priority 3: native model (snake-case get_struct()); no JAR-wrapper bridge.
        if hasattr(model, 'get_struct'):
            self._sn = model.get_struct()
            if self._sn is not None:
                return

        # Priority 4: Already a native NetworkStruct
        if hasattr(model, 'nclasses') and hasattr(model, 'nstations'):
            self._sn = model
            return

        raise ValueError(
            "Cannot extract a native NetworkStruct from model. Native solvers "
            "accept only native Network / NetworkStruct inputs (no JAR wrapper).")

    def runAnalyzer(self, _transient_grid=None) -> 'SolverSSA':
        """Run the SSA analysis."""
        if self._lal_composition:
            from ...lal.ssa import simulate
            ok, reason = self.supportsModelMethod(self.options.method)
            if not ok:
                raise LineUnsupportedError(reason, error_id='LINE:unsupported:Method')
            if self.options.lang != 'python':
                raise LineUnsupportedError('LAL SSA requires lang="python".', error_id='LINE:unsupported:Language')
            if (tuple(self.options.timespan) != (0.0, float('inf')) or self.options.config or
                    self.options.timestep is not None or self.options.record_events or self.options.record_syspath or
                    not np.isinf(self.options.timeout) or not np.isinf(self.options.cutoff)):
                raise LineUnsupportedError('LAL SSA does not yet support finite timespan, config, timestep, '
                                           'path recording, timeout or cutoff options.', error_id='LINE:unsupported:Option')
            snapshot = self.model._model()
            warmupfrac = 0 if self.options.warmupfrac is None else self.options.warmupfrac
            count = self.options.events if self.options.events is not None else self.options.samples
            method = str(self.options.method).lower().removeprefix('ssa.')
            result = simulate(snapshot, events=count, seed=self.options.seed, warmupfrac=warmupfrac,
                              method='nrm' if method == 'nrm' else 'ssa')
            truncated = bool(getattr(self.model, 'source_truncated', False))
            for table in (result.state_table, result.action_table):
                table.attrs.update(method=result.method, statistical=True, exact=False, seed=self.options.seed,
                                   events=result.events, duration=result.duration, absorbed=result.absorbed,
                                   warmupfrac=warmupfrac, truncated=truncated)
            self._result = result
            self._lal_signature = self._lal_cache_key(snapshot)
            return self
        if self.options.method == 'mlmc':
            raise LineUnsupportedError('SSA MLMC estimates finite-horizon rewards; use getTranReward', error_id='LINE:unsupported:Analysis')
        # see _kb/06-solver-catalog.md (Wrappers: "Python lang='java' opt-in JAR delegation")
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
                line_warning("SolverSSA", "lang='cpp' requested but the C++ solver is "
                             "unavailable (%s); falling back to lang='python'." % e)

        line_debug("SSA: using lang=python", options=self.options)

        # Reject features outside the SSA feature set rather than simulate a
        # different model (an FSP station ran as an infinite server); mirrors
        # MATLAB runAnalyzerChecks, which every solver passes through.
        model = getattr(self, 'model', None)
        if model is not None and hasattr(model, 'get_used_lang_features'):
            self.runAnalyzerChecks(self.options)

        # see _kb/06-solver-catalog.md (SSA: "Serial engine: finite capacity
        # regions (FCR), fork-join, immediate feedback")
        self._fj_foldback = None
        if self._sn is not None and getattr(self._sn, 'nodetype', None) is not None:
            _ntv = np.asarray(self._sn.nodetype).ravel()
            _has_fj = bool(np.any(_ntv == NodeType.FORK) or np.any(_ntv == NodeType.JOIN))
            if _has_fj:
                self._fjtag_require_network('SSA')
                self._sn = self._fjtag_expand(self._sn)

        # see _kb/06-solver-catalog.md (SSA main section) for FCR/SPN/trace-driven support
        from ...constants import ProcessType as _PT_early
        _trace_types = {getattr(_PT_early, n) for n in ('REPLAYER', 'TRACE')
                        if hasattr(_PT_early, n)}
        if _trace_types and getattr(self._sn, 'procid', None) is not None:
            for _row in np.atleast_2d(self._sn.procid):
                for _pid in _row:
                    if _pid in _trace_types:
                        raise LineUnsupportedError(
                            "This model uses a Replayer/Trace (trace-driven) distribution, "
                            "which SolverSSA cannot simulate (its rate-driven algorithm has no "
                            "trace representation). Use SolverLDES for trace-driven models.", error_id='LINE:unsupported:Replayer')

        # see _kb/06-solver-catalog.md (Wrappers: "Python LDES wrapper:
        # Breakdown rejection") -- same rationale applies to native SSA
        _hasbd = getattr(self._sn, 'hasbreakdown', None)
        if _hasbd is not None and np.any(np.asarray(_hasbd).ravel() == 1):
            _bd_nodes = [str(self._sn.nodenames[_i])
                         for _i in np.nonzero(np.asarray(_hasbd).ravel() == 1)[0]]
            raise LineUnsupportedError(
                "Station(s) %s declare server breakdowns, which SolverSSA does not "
                "simulate: the joint (queue, server status) chain is expanded only by "
                "SolverCTMC. Use SolverCTMC for models with set_breakdown."
                % ', '.join(_bd_nodes), error_id='LINE:unsupported:Breakdown')

        # Reneging/retrial are first-class sync events (refresh_sync /
        # after_event_station); the serial engine simulates them directly.
        from ...lang.base import SchedStrategy as _SchedStrategy
        sn = self._sn

        # Signal classes never occupy a station; cap capacity at 0 except at
        # EXT/Source, mirroring solver_ctmc.py and MATLAB solver_ssa.m.
        if (sn is not None and getattr(sn, 'issignal', None) is not None
                and getattr(sn, 'classcap', None) is not None):
            for _ist in range(int(sn.nstations)):
                if sn.sched[_ist] != _SchedStrategy.EXT:
                    for _r in range(int(sn.nclasses)):
                        if sn.issignal[_r]:
                            sn.classcap[_ist, _r] = 0

        # see _kb/06-solver-catalog.md (SSA: "Serial engine: heterogeneous
        # servers, PAS, signal classes")
        _mdl = getattr(self, 'model', None)
        if sn is not None and _mdl is not None:
            _stns = getattr(_mdl, '_stations', None) or []
            _cls = getattr(_mdl, '_classes', None) or []
            for _ist, _st in enumerate(_stns):
                if not (hasattr(_st, 'is_heterogeneous') and _st.is_heterogeneous()):
                    continue
                _served = [r for r in range(int(sn.nclasses)) if float(sn.rates[_ist, r]) > 0]
                if len(_served) > 1:
                    raise LineUnsupportedError(
                        "SolverSSA supports heterogeneous servers only for single-class "
                        "stations. Use SolverJMT or SolverLDES for multi-class heterogeneous servers.", error_id='LINE:unsupported:HeteroServers')
                if len(_served) != 1:
                    continue
                _r = _served[0]
                _jc = _cls[_r]
                _srvrates = []
                for _sty in _st.get_server_types():
                    _d = _st.get_hetero_service(_jc, _sty)
                    if _d is not None:
                        _gm = getattr(_d, 'getMean', None) or getattr(_d, 'get_mean', None)
                        _mval = _gm() if _gm is not None else None
                        if _mval and _mval > 0:
                            _srvrates += [1.0 / _mval] * int(_sty.get_num_of_servers())
                _c = len(_srvrates)
                _mu_base = float(sn.rates[_ist, _r])
                if _c > 0 and _mu_base > 0:
                    _njobs_sum = int(sum(int(nj) for nj in np.ravel(sn.njobs) if np.isfinite(nj)))
                    _Lh = max(_c, _njobs_sum, 1)
                    if sn.lldscaling is None or (hasattr(sn.lldscaling, 'size') and sn.lldscaling.size == 0):
                        sn.lldscaling = np.ones((int(sn.nstations), _Lh))
                    elif sn.lldscaling.shape[1] < _c:
                        _ext = np.ones((int(sn.nstations), _c))
                        _ext[:, :sn.lldscaling.shape[1]] = sn.lldscaling
                        for _b in range(sn.lldscaling.shape[1], _c):
                            _ext[:, _b] = np.ravel(sn.lldscaling[:, -1])
                        sn.lldscaling = _ext
                    for _n in range(1, sn.lldscaling.shape[1] + 1):
                        _lim = min(_n, _c)
                        sn.lldscaling[_ist, _n - 1] = sum(_srvrates[:_lim]) / (_mu_base * _lim)

        from ...api.solvers.ssa.handler import (
            solver_ssa, SolverSSAOptions as HandlerOptions
        )

        # Convert non-Markovian distributions to PH (matches
        # solver_ssa_analyzer.m:18); work on a private copy, as the CTMC path does.
        from ...constants import ProcessType
        _markovian = {ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP,
                      ProcessType.PH, ProcessType.APH, ProcessType.MAP,
                      ProcessType.COXIAN, ProcessType.COX2, ProcessType.MMPP2,
                      ProcessType.IMMEDIATE, ProcessType.DISABLED}
        _needs_toph = False
        if getattr(self._sn, 'procid', None) is not None:
            for _row in np.atleast_2d(self._sn.procid):
                for _pid in _row:
                    if _pid is None or (isinstance(_pid, float) and np.isnan(_pid)):
                        continue
                    if isinstance(_pid, ProcessType) and _pid not in _markovian:
                        _needs_toph = True
                        break
                if _needs_toph:
                    break
        if _needs_toph:
            import copy
            from ...api.sn import sn_nonmarkov_toph
            opts_dict = {}
            if hasattr(self.options, '__dict__'):
                opts_dict = {k: v for k, v in self.options.__dict__.items() if not k.startswith('_')}
            elif isinstance(self.options, dict):
                opts_dict = dict(self.options)
            # SSA draws a sample path, so its surrogate must be a genuine
            # phase-type: a matrix exponential has no sample path to draw.
            cfg = dict(opts_dict.get('config') or {})
            cfg['phfit'] = 'ph'
            opts_dict['config'] = cfg
            self._sn = sn_nonmarkov_toph(copy.deepcopy(self._sn), opts_dict)
            # nonmkv='none' leaves the raw law, which the engines cannot walk: they simulated SOMETHING (QLen 0.98
            # for an M/G/1 whose exact value is 0.77). Refuse it by name, as SolverCTMC does.
            if str(cfg.get('nonmkv', 'bernstein')).lower() == 'none':
                from ...api.sn.transforms import sn_nonmarkov_refuse_unconverted
                sn_nonmarkov_refuse_unconverted(self._sn, 'SolverSSA')

        # Create handler options
        handler_options = HandlerOptions(
            method=self.options.method,
            tol=self.options.tol,
            samples=self.options.samples,
            seed=self.options.seed,
            cutoff=self.options.cutoff,
            confidence_level=self.options.confidence_level,
            verbose=self.options.verbose,
            record_events=self.options.record_events,
            record_syspath=getattr(self.options, 'record_syspath', False),
            warmupfrac=getattr(self.options, 'warmupfrac', None),
            # None is "unset" in the options vocabulary (SolverLNOptions' default, adopted by every LN layer solver)
            timespan=tuple(getattr(self.options, 'timespan', None) or (0.0, float('inf'))),
            timeout=getattr(self.options, 'timeout', float('inf')),
            nreplicas=(self.options.config or {}).get('nreplicas'),
            state_space_gen=str((self.options.config or {}).get('state_space_gen', 'default')),
            timestep=getattr(self.options, 'timestep', None),
            confint=getattr(self.options, 'confint', False),
        )

        if _transient_grid is not None:
            from ...api.solvers.ssa.serial import solver_ssa_serial
            from ... import _timeutil as timeutil
            import copy
            handler_options.warmupfrac = 0.0
            replicas = (self.options.config or {}).get('nreplicas')
            if replicas is None:
                replicas = 8
            if not isinstance(replicas, (int, np.integer)) or replicas < 1:
                raise LineInputError('nreplicas must be a positive integer.', error_id='LINE:input:Option')
            mean = np.zeros((3, len(_transient_grid), self._sn.nstations, self._sn.nclasses))
            with timeutil.arm(timeutil.budget_of(handler_options)):
                for replica in range(replicas):
                    seed = (int(handler_options.seed or 0) + replica) % (2**32)
                    mean += solver_ssa_serial(copy.deepcopy(self._sn), handler_options,
                                              seed=seed, grid=_transient_grid) / replicas
            return mean

        # Run the solver - pass model for cache node details
        import time as _time
        _t0 = _time.time()
        self._result = solver_ssa(self._sn, handler_options, self.model)
        # The NRM engine returns no runtime, so the banner printed 0.000000s for
        # a run of seconds; the wall time around the engine call stands in.
        if not getattr(self._result, 'runtime', 0.0):
            try:
                self._result.runtime = _time.time() - _t0
            except AttributeError:  # a frozen result type: leave it as returned
                pass

        # Fold FJ auxiliary sibling-class columns back; recompute RN=QN/AN;
        # restore the original struct for tables.
        if getattr(self, '_fj_foldback', None) is not None:
            r = self._result
            _korig = self._fj_foldback[1]
            AN = self._fjtag_lift(r)
            # FJ siblings land in auxiliary classes; report the routing-derived
            # arrival rate on the original (folded) struct instead.
            r.A = AN[:, :_korig]
        else:
            from ...api.sn.getters import sn_pn_avg_rates
            r = self._result
            r.T, r.A, r.R = sn_pn_avg_rates(self._sn, r.Q, r.T, r.A, r.R)

        # Store cache statistics if available
        if hasattr(self._result, 'cache_stats') and self._result.cache_stats:
            self._cache_stats = self._result.cache_stats

        line_debug("SSA analysis complete: extracting results (nstations=%d, nclasses=%d)",
                   self._sn.nstations if self._sn else 0, self._sn.nclasses if self._sn else 0, options=self.options)

        # Extract names
        self._extract_names()

        # Print completion message (matches MATLAB verbose guard)
        if self.options.verbose:
            py_version = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
            runtime = self._result.runtime if hasattr(self._result, 'runtime') else 0.0
            method = self._result.method if hasattr(self._result, 'method') else 'serial'
            from line_solver.solvers.base import print_solver_banner
            print_solver_banner(f"SSA analysis [method: {method_label(self.options.method, method)}; type: {method_type('SSA', method_label(self.options.method, method))}; lang: python; env: {py_version}] completed in {runtime:.6f}s.")

        return self

    def _adjust_cache_results(self):
        """
        Adjust SSA results for networks with cache nodes.

        NOTE: This method is kept for backwards compatibility but is now
        largely a no-op since proper cache simulation is done in the handler.
        The handler properly simulates cache state with LRU and Zipf distribution.
        """
        if self._result is None or self._sn is None:
            return

        sn = self._sn
        I = sn.nnodes
        K = sn.nclasses
        M = sn.nstations

        # Find cache nodes
        cache_indices = []
        for ind in range(I):
            if ind < len(sn.nodetype) and sn.nodetype[ind] == NodeType.CACHE:
                cache_indices.append(ind)

        if not cache_indices:
            return

        # Get model nodes and classes
        model_nodes = self.model.get_nodes() if hasattr(self.model, 'get_nodes') else []
        model_classes = self.model.get_classes() if hasattr(self.model, 'get_classes') else []

        if not model_nodes or not model_classes:
            return

        # Compute and apply hit/miss probabilities for each cache
        for ind in cache_indices:
            cache_node = model_nodes[ind] if ind < len(model_nodes) else None
            if cache_node is None or not hasattr(cache_node, 'get_gamma_matrix'):
                continue

            gamma = cache_node.get_gamma_matrix(K)
            m_levels = cache_node._item_level_cap if hasattr(cache_node, '_item_level_cap') else np.array([1])

            # Compute hit/miss probabilities using FPI
            xi, pi0, pij, it = cache_xi_fp(gamma, m_levels)
            access_probs = np.sum(gamma, axis=1)
            total = np.sum(access_probs)
            if total > 0:
                access_probs = access_probs / total
            hit_rate = np.sum(access_probs * (1 - pi0))
            miss_rate = 1 - hit_rate

            # Store in cache node
            hp = np.zeros(K)
            mp = np.zeros(K)
            input_classes = []

            for k, job_class in enumerate(model_classes):
                h = cache_node._hit_class.get(job_class) if hasattr(cache_node, '_hit_class') else None
                m = cache_node._miss_class.get(job_class) if hasattr(cache_node, '_miss_class') else None
                if h is not None and m is not None:
                    hp[k] = hit_rate
                    mp[k] = miss_rate
                    h_idx = model_classes.index(h) if h in model_classes else -1
                    m_idx = model_classes.index(m) if m in model_classes else -1
                    if h_idx >= 0 and m_idx >= 0:
                        input_classes.append((k, h_idx, m_idx))

            if hasattr(cache_node, 'set_result_hit_prob'):
                cache_node.set_result_hit_prob(hp)
                cache_node.set_result_miss_prob(mp)

            # Adjust throughputs and queue lengths
            for (in_k, h_idx, m_idx) in input_classes:
                # Find station that serves hit/miss classes
                for ist in range(M):
                    T_hit = self._result.T[ist, h_idx]
                    T_miss = self._result.T[ist, m_idx]

                    if T_hit > 0 or T_miss > 0:
                        # Get response times
                        R_hit = self._result.R[ist, h_idx] if self._result.R[ist, h_idx] > 0 else 0.2
                        R_miss = self._result.R[ist, m_idx] if self._result.R[ist, m_idx] > 0 else 1.0

                        # see _kb/06-solver-catalog.md (SSA: "Warmup discard,
                        # and cache hit/miss accounting")
                        correct_cycle_time = hit_rate * R_hit + miss_rate * R_miss

                        # For closed network with N=1 job
                        correct_X_total = 1.0 / correct_cycle_time if correct_cycle_time > 0 else 1.0

                        # Compute correct throughputs
                        new_T_hit = correct_X_total * hit_rate
                        new_T_miss = correct_X_total * miss_rate

                        self._result.T[ist, h_idx] = new_T_hit
                        self._result.T[ist, m_idx] = new_T_miss

                        # Adjust queue lengths using Little's law
                        Q_hit = new_T_hit * R_hit
                        Q_miss = new_T_miss * R_miss
                        self._result.Q[ist, h_idx] = Q_hit
                        self._result.Q[ist, m_idx] = Q_miss
                        self._result.U[ist, h_idx] = Q_hit  # For delay node
                        self._result.U[ist, m_idx] = Q_miss

                        # Also update throughput at other stations for the input class
                        for jst in range(M):
                            if jst != ist and self._result.T[jst, in_k] > 0:
                                self._result.T[jst, in_k] = correct_X_total

    def _compute_retrieval_latency_ssa(self, sn, cache_param, cache_ind, TN, QN):
        """Retrieval-system expected latency of the current serial result; see
        ssa_retrieval_latency."""
        # Read the run's own occupancy off the instance. A result delegated to
        # the JAR or line-cli resolves `pi` LAZILY to the CTMC generator group
        # (jar_dispatch._JavaAvgResult._LAZY_ATTRS), which is not the SSA
        # occupancy and which line-cli refuses for SSA (`-a gen`), so getattr
        # turned every delegated cache model into an exception.
        res = self._result
        own = getattr(res, '__dict__', None) or {}
        pi = own.get('pi')
        uniq = own.get('uniqStates')
        return ssa_retrieval_latency(sn, cache_param, cache_ind, TN, QN, pi, uniq)

    def _extract_names(self):
        """Extract station and class names using stationToNode mapping."""
        if self._sn is None:
            self.station_names = []
            self.class_names = []
            return

        nstations = self._sn.nstations

        # Get station names using stationToNode mapping
        nodenames = list(self._sn.nodenames) if hasattr(self._sn, 'nodenames') and self._sn.nodenames else []
        stationToNode = self._sn.stationToNode if hasattr(self._sn, 'stationToNode') else None

        if stationToNode is not None and nodenames:
            stationToNode = np.asarray(stationToNode).flatten()
            self.station_names = []
            for i in range(nstations):
                if i < len(stationToNode):
                    node_idx = int(stationToNode[i])
                    if node_idx < len(nodenames):
                        self.station_names.append(nodenames[node_idx])
                    else:
                        self.station_names.append(f'Station{i}')
                else:
                    self.station_names.append(f'Station{i}')
        else:
            self.station_names = [f'Station{i}' for i in range(nstations)]

        # Get class names
        self.class_names = list(self._sn.classnames) if hasattr(self._sn, 'classnames') and self._sn.classnames else \
                          [f'Class{i}' for i in range(self._sn.nclasses)]

    # =========================================================================
    # Table Output
    # =========================================================================

    def getAvgTable(self) -> pd.DataFrame:
        """Get performance metrics table."""
        if self._lal_composition:
            self._ensureAvgResults()
            return self._result.state_table.copy()
        if self._result is None:
            self._ensureAvgResults()

        nstations = self._result.Q.shape[0]
        nclasses = self._result.Q.shape[1]

        # see _kb/06-solver-catalog.md (SSA: "Warmup discard, and cache hit/miss accounting")
        sn = self._sn
        if sn is not None and sn.nodeparam is not None:
            TN = self._result.T
            I = sn.nnodes
            R = sn.nclasses
            has_cache_update = False
            for ind in range(I):
                if sn.nodetype is not None and ind < len(sn.nodetype):
                    if sn.nodetype[ind] == NodeType.CACHE and ind in sn.nodeparam:
                        cache_param = sn.nodeparam[ind]

                        # Prefer actualhitprob already computed by handler.py
                        # over recomputing from station throughputs (fails for non-station cache).
                        existing_hitprob = getattr(cache_param, 'actualhitprob', None)
                        if existing_hitprob is not None and np.any(existing_hitprob > 0):
                            existing_missprob = getattr(cache_param, 'actualmissprob', None)
                            if existing_missprob is None:
                                existing_missprob = 1.0 - existing_hitprob
                            # Set result on Cache node in model
                            if hasattr(self, 'model') and hasattr(self.model, '_nodes') and ind < len(self.model._nodes):
                                cache_node = self.model._nodes[ind]
                                if hasattr(cache_node, 'set_result_hit_prob'):
                                    cache_node.set_result_hit_prob(existing_hitprob)
                                if hasattr(cache_node, 'set_result_miss_prob'):
                                    cache_node.set_result_miss_prob(existing_missprob)
                            has_cache_update = True
                            continue

                        # Fallback: compute from station throughputs
                        hitclass = getattr(cache_param, 'hitclass', np.array([]))
                        missclass = getattr(cache_param, 'missclass', np.array([]))
                        nclass = len(hitclass) if hasattr(hitclass, '__len__') else R
                        ist = int(sn.nodeToStation[ind]) if hasattr(sn, 'nodeToStation') and sn.nodeToStation is not None and ind < len(sn.nodeToStation) else -1

                        cache_param.actualhitprob = np.zeros(nclass)
                        cache_param.actualmissprob = np.zeros(nclass)

                        for k in range(nclass):
                            h = int(hitclass[k]) if k < len(hitclass) else -1
                            m = int(missclass[k]) if k < len(missclass) else -1
                            if h >= 0 and m >= 0 and ist >= 0 and ist < TN.shape[0]:
                                t_hit = TN[ist, h] if h < TN.shape[1] else 0
                                t_miss = TN[ist, m] if m < TN.shape[1] else 0
                                t_total = t_hit + t_miss
                                if t_total > 0:
                                    cache_param.actualhitprob[k] = t_hit / t_total
                                    cache_param.actualmissprob[k] = t_miss / t_total
                                    has_cache_update = True

                        # Set result on Cache node in model
                        if hasattr(self, 'model') and hasattr(self.model, '_nodes') and ind < len(self.model._nodes):
                            cache_node = self.model._nodes[ind]
                            if hasattr(cache_node, 'set_result_hit_prob'):
                                cache_node.set_result_hit_prob(cache_param.actualhitprob)
                            if hasattr(cache_node, 'set_result_miss_prob'):
                                cache_node.set_result_miss_prob(cache_param.actualmissprob)

            # Refresh chains to recompute visits with actual hit/miss probabilities
            if has_cache_update and hasattr(self, 'model') and hasattr(self.model, '_refresh_chains'):
                self.model._refresh_chains()
                self.model._refresh_fork_join_visits()
                if hasattr(self.model, '_sn'):
                    sn = self.model._sn
                    self._sn = sn

        # Make copies of station-level metrics (to avoid modifying originals)
        QN = self._result.Q.copy()
        UN = self._result.U.copy()
        RN = self._result.R.copy()
        TN = self._result.T.copy()

        # Zero out metrics for classes that don't visit stations based on visit ratios
        # This matches MATLAB getAvg.m behavior (lines 163-180)
        hasForkJoin = False
        hasSPN = False
        if hasattr(sn, 'nodetype') and sn.nodetype is not None:
            # sn.nodetype may be a list, on which == against an enum member is one False rather than elementwise
            _ntv = np.asarray(sn.nodetype, dtype=object)
            hasForkJoin = np.any(_ntv == NodeType.FORK) and np.any(_ntv == NodeType.JOIN)
            # an SPN row is its own measure (a Place, or a FLUID place that no chain visits), never zeroed by visits
            hasSPN = np.any(_ntv == NodeType.PLACE) or np.any(_ntv == NodeType.TRANSITION)

        if sn is not None and hasattr(sn, 'nchains') and sn.nchains > 0 and not hasSPN:
            if hasattr(sn, 'chains') and sn.chains is not None and hasattr(sn, 'visits') and sn.visits:
                chains_arr = np.asarray(sn.chains)
                # Get station-to-stateful mapping (visits are indexed by stateful node, not station)
                stationToStateful = None
                if hasattr(sn, 'stationToStateful') and sn.stationToStateful is not None:
                    stationToStateful = np.asarray(sn.stationToStateful).flatten().astype(int)
                for k in range(nclasses):
                    # Find chains containing this class
                    chains_with_class = np.where(chains_arr[:, k] > 0)[0] if k < chains_arr.shape[1] else []
                    if len(chains_with_class) > 0:
                        c = chains_with_class[0]  # Use first chain (classes typically in one chain)
                        if c in sn.visits and sn.visits[c] is not None:
                            visits_c = np.asarray(sn.visits[c])
                            for i in range(nstations):
                                # Convert station index to stateful index for visits lookup
                                stateful_idx = stationToStateful[i] if stationToStateful is not None and i < len(stationToStateful) else i
                                if stateful_idx < visits_c.shape[0] and k < visits_c.shape[1]:
                                    if visits_c[stateful_idx, k] == 0:
                                        # For fork-join, trust non-zero simulation results
                                        if hasForkJoin and (QN[i, k] > GlobalConstants.FineTol or
                                                           UN[i, k] > GlobalConstants.FineTol or
                                                           TN[i, k] > GlobalConstants.FineTol):
                                            continue
                                        # Zero out station-level metrics
                                        QN[i, k] = 0
                                        UN[i, k] = 0
                                        RN[i, k] = 0
                                        TN[i, k] = 0

        # Recompute ResidT and ArrivalRate after zeroing
        if sn is not None and sn.visits:
            WN = sn_get_residt_from_respt(sn, RN, None)
        else:
            WN = RN.copy()

        # Get arrival rates from result or compute from throughputs
        if self._result.A is not None:
            AN = self._result.A.copy()
            # Also zero AN for non-visiting classes
            if sn is not None and hasattr(sn, 'nchains') and sn.nchains > 0 and not hasSPN:
                if hasattr(sn, 'chains') and sn.chains is not None and hasattr(sn, 'visits') and sn.visits:
                    chains_arr = np.asarray(sn.chains)
                    # Get station-to-stateful mapping (visits are indexed by stateful node, not station)
                    stationToStateful = None
                    if hasattr(sn, 'stationToStateful') and sn.stationToStateful is not None:
                        stationToStateful = np.asarray(sn.stationToStateful).flatten().astype(int)
                    for k in range(nclasses):
                        chains_with_class = np.where(chains_arr[:, k] > 0)[0] if k < chains_arr.shape[1] else []
                        if len(chains_with_class) > 0:
                            c = chains_with_class[0]
                            if c in sn.visits and sn.visits[c] is not None:
                                visits_c = np.asarray(sn.visits[c])
                                for i in range(nstations):
                                    # Convert station index to stateful index for visits lookup
                                    stateful_idx = stationToStateful[i] if stationToStateful is not None and i < len(stationToStateful) else i
                                    if stateful_idx < visits_c.shape[0] and k < visits_c.shape[1]:
                                        if visits_c[stateful_idx, k] == 0 and not (hasForkJoin and AN[i, k] > GlobalConstants.FineTol):
                                            AN[i, k] = 0
        else:
            AN = sn_get_arvr_from_tput(sn, TN, None)
        # JSQ/SQ dispatchers: the routing matrix holds only the static split
        if sn is not None:
            from ...api.sn.getters import sn_arvr_state_dependent_balance
            AN, WN = sn_arvr_state_dependent_balance(sn, AN, TN, WN)

        # Identify source and cache stations
        source_stations = set()
        cache_stations = set()
        nodetype = self._sn.nodetype if hasattr(self._sn, 'nodetype') else None
        if nodetype is not None:
            stationToNode = self._sn.stationToNode
            if stationToNode is not None:
                stationToNode = np.asarray(stationToNode).flatten()
                nodetype_arr = np.asarray(nodetype) if not isinstance(nodetype, np.ndarray) else nodetype
                for i in range(nstations):
                    if i < len(stationToNode):
                        node_idx = int(stationToNode[i])
                        if node_idx < len(nodetype_arr):
                            nt = nodetype_arr[node_idx]
                            nt_val = nt.value if hasattr(nt, 'value') else int(nt)
                            if nt_val == 0:  # SOURCE
                                source_stations.add(i)
                            elif nt_val == 6:  # CACHE
                                cache_stations.add(i)

        for i in source_stations:
            if i < nstations:
                QN[i, :] = 0.0
                UN[i, :] = 0.0
                RN[i, :] = 0.0
                if i < WN.shape[0]:
                    WN[i, :] = 0.0
                if i < AN.shape[0]:
                    AN[i, :] = 0.0
                if hasattr(self._sn, 'rates') and self._sn.rates is not None:
                    rates = np.asarray(self._sn.rates)
                    stationToNode = np.asarray(self._sn.stationToNode).flatten()
                    node_idx = int(stationToNode[i])
                    if node_idx < rates.shape[0]:
                        r_max = min(nclasses, rates.shape[1])
                        TN[i, :r_max] = rates[node_idx, :r_max]

        valid_stations = [i for i in range(nstations) if i not in cache_stations]
        station_labels = [self.station_names[i] if i < len(self.station_names) else f'Station{i}' for i in valid_stations]
        class_labels = [self.class_names[r] if r < len(self.class_names) else f'Class{r}' for r in range(nclasses)]

        from ..base import build_avg_table
        if valid_stations and WN.shape[:2] >= (nstations, nclasses) and AN.shape[:2] >= (nstations, nclasses):
            df = build_avg_table(
                station_labels,
                class_labels,
                QN[valid_stations, :nclasses],
                UN[valid_stations, :nclasses],
                RN[valid_stations, :nclasses],
                WN[valid_stations, :nclasses],
                AN[valid_stations, :nclasses],
                TN[valid_stations, :nclasses],
            )
        else:
            df = pd.DataFrame(columns=['Station', 'JobClass', 'QLen', 'Util',
                                       'RespT', 'ResidT', 'ArvR', 'Tput'])

        # options.confint: the batch-means half-widths next to the means (avg table *CI columns)
        from ..base import parse_confint, append_ci_columns
        _res = self._result
        if parse_confint(getattr(self.options, 'confint', False))[0] and getattr(_res, 'QNCI', None) is not None:
            ci = {'Q': _res.QNCI, 'U': _res.UNCI, 'R': _res.RNCI, 'W': _res.WNCI, 'A': _res.ANCI, 'T': _res.TNCI}
            # a Source row is reported as a fixed rate (zeros above), so no interval is formed for it
            ci = {k_: np.array(v_, dtype=float) for k_, v_ in ci.items()}
            for i in source_stations:
                for v_ in ci.values():
                    v_[i, :] = 0.0
            df = append_ci_columns(df, station_labels, class_labels, ci)

        # Wrap in IndexedTable for consistent formatting
        result = IndexedTable(df, copy=False)

        if not self._table_silent and len(df) > 0:
            print(result)

        return result

    # =========================================================================
    # Individual Metric Accessors
    # =========================================================================

    def getAvgQLen(self) -> np.ndarray:
        """Get average queue lengths."""
        self._require_network_metrics('getAvgQLen')
        if self._result is None:
            self._ensureAvgResults()
        return self._result.Q.copy()

    def getAvgUtil(self) -> np.ndarray:
        """Get average utilizations."""
        self._require_network_metrics('getAvgUtil')
        if self._result is None:
            self._ensureAvgResults()
        return self._result.U.copy()

    def getAvgRespT(self) -> np.ndarray:
        """Get average response times."""
        self._require_network_metrics('getAvgRespT')
        if self._result is None:
            self._ensureAvgResults()
        return self._result.R.copy()

    def getAvgResidT(self) -> np.ndarray:
        """Get average residence times (M x K).

        Residence time is computed from response time using visit ratios:
        WN[ist,k] = RN[ist,k] * V[ist,k] / V[refstat,refclass]
        """
        self._require_network_metrics('getAvgResidT')
        if self._result is None:
            self._ensureAvgResults()

        # Compute ResidT using proper visit ratios from network structure
        if self._sn is not None and self._sn.visits:
            return sn_get_residt_from_respt(self._sn, self._result.R, None)
        else:
            # Fallback: ResidT = RespT (no visit information available)
            return self._result.R.copy()

    def getAvgWaitT(self) -> np.ndarray:
        """Get average waiting times."""
        self._require_network_metrics('getAvgWaitT')
        if self._result is None:
            self._ensureAvgResults()

        R = self._result.R.copy()
        if hasattr(self._sn, 'rates') and self._sn.rates is not None:
            rates = np.asarray(self._sn.rates)
            S = np.zeros_like(rates)
            nonzero = rates > 0
            S[nonzero] = 1.0 / rates[nonzero]
            W = R - S
            W = np.maximum(W, 0.0)
            return W
        return R

    def getAvgTput(self) -> np.ndarray:
        """Get average throughputs."""
        self._require_network_metrics('getAvgTput')
        if self._result is None:
            self._ensureAvgResults()
        return self._result.T.copy()

    def getStartRate(self) -> np.ndarray:
        """(nstations x nclasses) rate at which a class-r job BEGINS or RESUMES
        holding a server at station i, estimated over the simulated path.

        At a lossless station with no in-service abandonment

            getStartRate == getAvgTput + getPreemptRate

        up to simulation error; SolverCTMC.getStartRate reports the exact value,
        so the two are compared with a two-sample t-test rather than an equality.
        """
        if self._result is None or getattr(self._result, 'startRate', None) is None:
            self._ensureAvgResults()
        rate = getattr(self._result, 'startRate', None)
        if rate is None:
            raise RuntimeError("This solver run produced no START rates.")
        return np.asarray(rate).copy()

    def getPreemptRate(self) -> np.ndarray:
        """(nstations x nclasses) rate at which a class-r job HOLDING A SERVER
        at station i is pushed back into the buffer. Zero at a non-preemptive
        station."""
        if self._result is None or getattr(self._result, 'preemptRate', None) is None:
            self._ensureAvgResults()
        rate = getattr(self._result, 'preemptRate', None)
        if rate is None:
            raise RuntimeError("This solver run produced no PREEMPT rates.")
        return np.asarray(rate).copy()

    def getAvgArvR(self) -> np.ndarray:
        """Get average arrival rates."""
        self._require_network_metrics('getAvgArvR')
        if self._result is None:
            self._ensureAvgResults()
        if self._result.A is not None:
            return self._result.A.copy()
        # Fallback: compute from throughputs if A not available
        return sn_get_arvr_from_tput(self._sn, self._result.T, None)

    def getAvgSysRespT(self) -> np.ndarray:
        """Get system response times.

        Note:
            For closed networks: uses Little's Law C = N/X
            For open networks: sum of response times across all stations
        """
        self._require_network_metrics('getAvgSysRespT')
        if self._result is None:
            self._ensureAvgResults()

        X = self._result.X.flatten()
        njobs = self._sn.njobs.flatten() if self._sn is not None and hasattr(self._sn, 'njobs') else None
        nclasses = len(X)
        C = np.zeros(nclasses)

        for k in range(nclasses):
            if njobs is not None and k < len(njobs) and np.isfinite(njobs[k]):
                # Closed class: use Little's Law (matching MATLAB getAvgSys.m line 135)
                if X[k] > 0:
                    C[k] = njobs[k] / X[k]
                else:
                    C[k] = np.inf
            else:
                # Open class: sum of response times across all stations
                R = self._result.R
                C[k] = np.sum(R[:, k])

        return C

    def getAvgSysTput(self) -> np.ndarray:
        """Get system throughputs."""
        self._require_network_metrics('getAvgSysTput')
        if self._result is None:
            self._ensureAvgResults()
        return self._result.X.flatten()

    # =========================================================================
    # SSA-Specific Methods
    # =========================================================================

    def getConfidenceIntervals(self) -> Dict[str, np.ndarray]:
        """
        Get confidence intervals for all metrics.

        Returns:
            Dict with keys 'Q_ci', 'U_ci', 'R_ci', 'T_ci'
        """
        self._require_network_model('getConfidenceIntervals')
        if self._result is None:
            self._ensureAvgResults()

        return {
            'Q_ci': self._result.Q_ci if self._result.Q_ci is not None else np.array([]),
            'U_ci': self._result.U_ci if self._result.U_ci is not None else np.array([]),
            'R_ci': self._result.R_ci if self._result.R_ci is not None else np.array([]),
            'T_ci': self._result.T_ci if self._result.T_ci is not None else np.array([]),
        }

    def getTotalSimulatedTime(self) -> float:
        """Get total simulated time.

        The simulated time the estimates average over, after the warmup
        discard. On a LAL composition it is the measured duration of the LAL
        run (the ``duration`` attribute of its tables), which is Inf when the
        run reached an absorbing state, whose limiting occupation the tables
        then report.
        """
        if self._lal_composition:
            self._ensureAvgResults()
            return float(self._result.duration)
        if self._result is None:
            self._ensureAvgResults()
        return self._result.total_time

    def getSampleCount(self) -> int:
        """Get number of samples collected.

        On a LAL composition, the number of events the LAL run fired after the
        warmup discard (the ``events`` attribute of its tables): the budget
        options.samples (or options.events) less floor(warmupfrac * budget),
        and fewer when the run reached an absorbing state.
        """
        if self._lal_composition:
            self._ensureAvgResults()
            return int(self._result.events)
        if self._result is None:
            self._ensureAvgResults()
        return self._result.samples

    # =========================================================================
    # Sampling Methods (SSA Supports Sampling)
    # =========================================================================

    def sample(self, node, numEvents: int = None) -> 'SamplePath':
        """
        The sample path of one stateful node, as MATLAB @SolverSSA/sample.

        A single serial run of `numEvents` steps (default `options.samples`)
        whose `t` holds one entry per state step and whose `state` holds the
        node's raw state rows, row k being the state occupied until `t[k]`.
        `event` carries the events of the whole run, not only the node's: the
        synchronizations that fired (active then passive half), then the
        PREEMPT and START tags of the same step, as the reference expands
        them. The previous average result is left in place.

        Args:
            node: Node object or node index (1-based)
            numEvents: Number of steps to simulate (default: options.samples)

        Returns:
            SamplePath(handle=node, t, state, event, isaggregate=False)
        """
        if self._lal_composition:
            raise LineUnsupportedError('LAL SSA sample paths are not yet exposed.', error_id='LINE:unsupported:Analysis')
        if self.options.method == 'mlmc':
            raise ValueError('SSA MLMC estimates rewards; use getTranReward')
        if self.options.method in ('tstep', 'ssa.tstep'):
            raise LineUnsupportedError("SSA 'tstep' returns steady-state averages only; it records no sample path (use another SSA method for sample/sampleAggr/sampleSys/sampleSysAggr).", error_id='LINE:unsupported:Method')
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import sample_via_jar
            return sample_via_jar(self, node, numEvents)
        if getattr(self.options, 'lang', 'python') == 'cpp':
            return self._sample_via_cpp(node, numEvents)
        isf = self._stateful_of(node)
        t, blocks, events = self._trajectory(numEvents)
        ind1 = sample_node_index0(node) + 1
        out = SamplePath()
        out.handle = node
        out.t = t
        out.state = blocks[isf]
        # a node's sample path carries that node's events only (the
        # cross-codebase sample* contract, _kb/07)
        out.event = [e for e in events if e.node == ind1]
        out.isaggregate = False
        return out

    def _stateful_of(self, node) -> int:
        """The stateful index of a node argument; a stateless node is refused."""
        from line_solver.api.io.errors import LineInputError
        sn = self._sn if self._sn is not None else self.model.get_struct()
        ind = sample_node_index0(node)
        isf = int(np.ravel(sn.nodeToStateful)[ind]) if ind < np.size(sn.nodeToStateful) else -1
        if isf < 0:
            raise LineInputError(
                "sample: node %d is not a stateful node, so it has no sample path"
                % (ind + 1), error_id='LINE:input:Argument')
        return isf

    def _trajectory(self, numEvents):
        """One serial run with the system path and the event log recorded.

        Returns `(t, blocks, events)`: the step times, one raw state block per
        stateful node (EXACTLY `numEvents` rows unless a budget stopped the run
        earlier) and the run's events. The run is drawn one step longer and
        cut: the draws are sequential, so the first `numEvents` rows are those
        of a run of that length, and the extra row is the successor state the
        last step's PHASE and DROP fill reads (`_refine_events`). Every option
        touched and the previous result are restored, so a later getAvg* reads
        what it read before.
        """
        n = int(numEvents) if numEvents is not None else int(self.options.samples)
        saved = {k: getattr(self.options, k, None)
                 for k in ('samples', 'method', 'record_events', 'record_syspath')}
        prev_result = self._result
        # The next-reaction engine keeps no step log, so the trajectory is the
        # serial engine's; the reference forces the same method (sample.m).
        self.options.samples = n + 1
        self.options.method = 'serial'
        self.options.record_events = True
        self.options.record_syspath = True
        self._result = None
        try:
            self.runAnalyzer()
            res = self._result
        finally:
            for k, v in saved.items():
                setattr(self.options, k, v)
            self._result = prev_result

        path = getattr(res, 'tranSysState', None)
        if not path:
            raise LineUnsupportedError(
                "SolverSSA did not record a system trajectory for this model.",
                error_id='LINE:unsupported:SamplePath')
        t_full = np.asarray(path[0], dtype=float).ravel()
        full = [np.atleast_2d(np.asarray(path[1 + isf], dtype=float))
                for isf in range(len(path) - 1)]
        # The serial engine keeps a Source as its phase block alone; the LINE
        # State row (sn.state, MATLAB's sample path) is [Inf | phase blocks],
        # so the Source block is reported at that width.
        sn = self._sn
        sf2node = np.ravel(np.asarray(sn.statefulToNode, dtype=int))
        n2st = np.ravel(np.asarray(sn.nodeToStation, dtype=int))
        for isf, b in enumerate(full):
            ind = int(sf2node[isf])
            ist = int(n2st[ind]) if ind < n2st.size else -1
            sched = None
            if ist >= 0:
                sched = sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]
            if getattr(sched, 'name', str(sched)) == 'EXT' and b.size > 0 \
                    and not np.all(np.isinf(b[:, 0])):
                full[isf] = np.hstack([np.full((b.shape[0], 1), np.inf), b])
        t = t_full[:n]
        blocks = [b[:t.size] for b in full]
        events = self._events_of(res, t[-1] if t.size else -np.inf)
        self._refine_events(events, t, full)
        return t, blocks, events

    def _refine_events(self, events, t, full):
        """Fill, from each step's successor state, what the sync alone does not say.

        A PHASE event gets the 1-based phase whose occupancy of its class rose
        over the step (0 when no single phase did). A passive ARV at a station
        whose drop rule for the class is DROP, that leaves the station's count of
        the class unchanged and is not a self-loop of the step's active node, was
        a LOSS and is reported as DROP. Row k of a block is the state occupied
        until t[k], so the step at t[k] goes from row k to row k+1. A step whose
        successor row was not drawn (a budget stop) is left as the sync names it.
        Same rule as the JAR SolverSSA and MATLAB @SolverSSA sample paths.
        """
        from ...api.state.marginal import toMarginal
        from ...constants import DropStrategy
        sn = self._sn
        n2s = np.ravel(np.asarray(sn.nodeToStateful))
        n2st = np.ravel(np.asarray(sn.nodeToStation))
        droprule = getattr(sn, 'droprule', None)
        nrows = full[0].shape[0] if full else 0
        step_of = {float(tk): k for k, tk in enumerate(np.ravel(t))}
        i = 0
        while i < len(events):
            te = events[i].t
            j = i
            while j < len(events) and events[j].t == te:
                j += 1
            k = step_of.get(float(te), -1)
            if 0 <= k and k + 1 < nrows:
                active = next((e.node for e in events[i:j]
                               if e.event not in ('ARV', 'START', 'PREEMPT')), -1)
                for q in range(i, j):
                    e = events[q]
                    if e.event not in ('PHASE', 'ARV'):
                        continue
                    ind = e.node - 1
                    ist = int(n2st[ind]) if ind < n2st.size else -1
                    isf = int(n2s[ind]) if ind < n2s.size else -1
                    if ist < 0 or isf < 0:
                        continue
                    r = e.class_idx - 1
                    pair = full[isf][k:k + 2, :]
                    _ni, nir, _sir, kir = toMarginal(sn, ind, pair)
                    if e.event == 'PHASE':
                        kir = np.asarray(kir, dtype=float)
                        rose = [h for h in range(kir.shape[2])
                                if kir[1, r, h] > kir[0, r, h]] if kir.ndim == 3 else []
                        e.phase = rose[0] + 1 if len(rose) == 1 else 0
                    elif (e.node != active and droprule is not None
                          and int(np.asarray(droprule)[ist, r]) == int(DropStrategy.DROP)):
                        nir = np.asarray(nir, dtype=float)
                        if nir[1, r] == nir[0, r]:
                            e.event = 'DROP'
            i = j

    def _events_of(self, res, t_end):
        """The run's SampleEvents in MATLAB order, up to and including `t_end`.

        Each fired synchronization gives its active half then its passive half
        (the sn.sync entry sample.m expands), and the step's PREEMPT then START
        tags follow; nodes and classes are 1-based, the event a name. The
        passive half of a LOCAL synchronization (a phase move, a reneging, ...)
        is the LOCAL event on the virtual node nnodes+1, as refreshSync.m names
        it, so it is kept although it has no stateful index.
        """
        from ...constants import EventType
        sn = self._sn
        sf2node = np.ravel(np.asarray(sn.statefulToNode, dtype=int))
        local_node = int(sn.nnodes) + 1

        def _name(ev):
            return ev.name if hasattr(ev, 'name') else EventType(int(ev)).name

        keyed = []
        seq = 0
        for (t, _ss, src_k, _ds, dst_k, src_isf, dst_isf, ev_a, ev_p) in (res.event_log or []):
            if t > t_end:
                continue
            for (isf, k, ev) in ((src_isf, src_k, ev_a), (dst_isf, dst_k, ev_p)):
                if ev is None:
                    continue
                if isf >= 0:
                    node = int(sf2node[isf]) + 1
                elif _name(ev) == 'LOCAL' and k >= 0:
                    node = local_node
                else:
                    continue
                keyed.append(((float(t), 0, seq),
                              SampleEvent(t=float(t), node=node,
                                          class_idx=int(k) + 1, event=_name(ev))))
                seq += 1
        for (t, _st, cls_idx, kind, isf) in (getattr(res, 'tag_log', None) or []):
            if t > t_end or isf < 0:
                continue
            keyed.append(((float(t), 1, seq),
                          SampleEvent(t=float(t), node=int(sf2node[isf]) + 1,
                                      class_idx=int(cls_idx) + 1,
                                      event='PREEMPT' if kind == 1 else 'START')))
            seq += 1
        keyed.sort(key=lambda kv: kv[0])
        return [e for _k, e in keyed]

    def _sample_via_cpp(self, node, numEvents, aggregate: bool = False) -> 'SamplePath':
        """
        `sample` under lang='cpp': the trajectory from `-s ssa -a sample`.

        THE EVENT COLUMN IS A SYNCHRONIZATION INDEX, not a (node, class, kind)
        triple, so it is expanded here against the model's own sync list -- the
        same list the native path walks. What the engine decided is WHICH
        synchronization fired and WHEN; the descriptor behind the index is
        model structure and carries no simulated quantity.
        """
        from ..cpp_dispatch import sample_path_via_cpp
        from ...lang.sync import refresh_sync

        sn = self._sn if self._sn is not None else self.model.get_struct()
        ind = int(getattr(node, 'index', node))
        nevents = int(numEvents) if numEvents is not None else int(self.options.samples)
        seed = getattr(self.options, 'seed', None)
        p = sample_path_via_cpp(self, nevents, node=ind - 1,
                                seed=int(seed) if seed else None)

        path = SamplePath()
        path.handle = node
        path.t = p['t']
        path.state = (np.atleast_2d(np.asarray(p.get('nodeAggr'), dtype=float)) if aggregate
                      else p.get('nodeState'))
        sync = refresh_sync(sn)
        t = np.asarray(p['t'], dtype=float)
        events = []
        for i, e in enumerate(p['event']):
            # None is the absorbing step: no synchronization fired there, and an
            # index would name one that did not.
            if e is None or e < 0 or e >= len(sync):
                continue
            when = float(t[i]) if i < t.size else float('nan')
            for arm in (sync[e].active, sync[e].passive):
                if arm is None:
                    continue
                events.append(SampleEvent(t=when, node=int(arm.node) + 1,
                                          class_idx=int(arm.job_class) + 1,
                                          event=arm.event.name))
        path.event = events
        path.isaggregate = aggregate
        return path

    def sampleAggr(self, node, numEvents: int = None) -> 'SamplePath':
        """`sample` with the node's state as per-class job counts (MATLAB nir).

        `state` is (rows x R): the per-class marginal of each raw row, which is
        @SolverSSA/sampleAggr's State.toMarginal of the same path.
        """
        if self._lal_composition:
            raise LineUnsupportedError('LAL SSA sample paths are not yet exposed.', error_id='LINE:unsupported:Analysis')
        if self.options.method == 'mlmc':
            raise ValueError('SSA MLMC estimates rewards; use getTranReward')
        if self.options.method in ('tstep', 'ssa.tstep'):
            raise LineUnsupportedError("SSA 'tstep' returns steady-state averages only; it records no sample path (use another SSA method for sample/sampleAggr/sampleSys/sampleSysAggr).", error_id='LINE:unsupported:Method')
        lang = getattr(self.options, 'lang', 'python')
        if lang == 'cpp':
            return self._sample_via_cpp(node, numEvents, aggregate=True)
        path = self.sample(node, numEvents)
        ind = sample_node_index0(node)
        if path.state is not None and np.size(path.state) > 0:
            raw = np.atleast_2d(np.asarray(path.state, dtype=float))
            path.state = np.vstack([self._marginal_of(ind, raw[k])
                                    for k in range(raw.shape[0])])
        path.isaggregate = True
        return path

    def sampleSys(self, numEvents: int = None, aggregate: bool = False) -> 'SamplePath':
        """The system sample path: the state of EVERY stateful node over time.

        `handle` lists the stateful nodes, `state` holds one block per stateful
        node with that node's rows at the epochs in `t` (so the k-th row of every
        block is one instant of the system, occupied until `t[k]`), and `event`
        the run's events as in `sample`. At most `numEvents` rows. With
        `aggregate` the blocks carry per-class job counts instead of the raw
        rows, which is `sampleSysAggr`. The previous average result is kept.
        """
        if self._lal_composition:
            raise LineUnsupportedError('LAL SSA sample paths are not yet exposed.', error_id='LINE:unsupported:Analysis')
        if self.options.method == 'mlmc':
            raise ValueError('SSA MLMC estimates rewards; use getTranReward')
        if self.options.method in ('tstep', 'ssa.tstep'):
            raise LineUnsupportedError("SSA 'tstep' returns steady-state averages only; it records no sample path (use another SSA method for sample/sampleAggr/sampleSys/sampleSysAggr).", error_id='LINE:unsupported:Method')
        lang = getattr(self.options, 'lang', 'python')
        if lang != 'python':
            raise LineUnsupportedError(
                "SolverSSA.sampleSys runs the native serial engine only; lang=%r "
                "has no system sample path here" % lang,
                error_id='LINE:unsupported:Analysis')
        t, blocks, events = self._trajectory(numEvents)
        sn = self._sn
        if aggregate:
            blocks = [np.vstack([self._marginal_of(int(sn.statefulToNode[isf]), b[k])
                                 for k in range(b.shape[0])]) if b.shape[0] else
                      np.zeros((0, sn.nclasses))
                      for isf, b in enumerate(blocks)]
        out = SamplePath()
        # the node objects where the model has them; a node the solver added
        # (fork-join expansion) is named by its 1-based index
        nodes = self.model.get_nodes() if hasattr(self.model, 'get_nodes') else []
        out.handle = [nodes[int(i)] if int(i) < len(nodes) else int(i) + 1
                      for i in np.ravel(sn.statefulToNode)]
        out.t = t
        out.state = blocks
        out.event = events
        out.isaggregate = aggregate
        return out

    # =========================================================================
    # CDF and Percentile Methods
    # =========================================================================

    def getCdfRespT(self, R: Optional[np.ndarray] = None) -> List[Dict]:
        """Not available: SolverSSA does not record per-job response times.

        A simulator must report what it measured. The base exponential fit
        carries no information about the tail and would be indistinguishable,
        to the caller, from a measured distribution. SSA samples state
        trajectories, not per-job sojourn times, so there is nothing to build
        an empirical CDF from -- the reference @SolverSSA/getCdfRespT.m refuses
        by name, line-cli refuses -s ssa -a cdf, and so does this port.
        """
        if getattr(self.options, 'lang', 'python') == 'cpp':
            # lang='cpp' cannot serve this getter; the reason is named, not
            # blanket, as in the reference's CPPLINE.cppUnsupported arm
            from ..cpp_dispatch import cpp_unsupported
            cpp_unsupported(
                self, 'getCdfRespT',
                "SolverSSA records no per-job response times on either side, so line-cli "
                "refuses -s ssa -a cdf by name, and so does the reference: "
                "@SolverSSA/getCdfRespT.m raises. Use SolverJMT for a measured CDF, "
                "SolverFLD or SolverMAM for an analytical one")
        raise LineUnsupportedError(
            "SolverSSA does not record per-job response times, so it cannot return an "
            "empirical response time CDF. Use SolverJMT for a measured CDF, or "
            "getPerctRespT(..., 'forktail') for the analytical fork-join tail.", error_id='LINE:unsupported:Analysis')

    def getPerctRespT(
        self,
        percentiles: Optional[List[float]] = None,
        jobclass: Optional[int] = None,
        method: Optional[str] = None
    ) -> Tuple[List[Dict], pd.DataFrame]:
        """Extract percentiles from response time distribution.

        SSA records no per-job response times, so the default route -- reading
        getCdfRespT, as the reference's @NetworkSolver/getPerctRespT.m does --
        errors like the reference; only the ForkTail approximation is served.
        This used to fabricate exponential percentiles from the mean, which is
        indistinguishable, to the caller, from a measured tail.
        """
        if method is not None and method.lower() == 'forktail':
            # Fork-join request tail latency; mirrors the MATLAB entry point
            # @NetworkSolver/getPerctRespT.m with method='forktail'
            from ...api.fjnative import forktail_percentiles
            if percentiles is None:
                percentiles = [10, 25, 50, 75, 90, 95, 99]
            return forktail_percentiles(self, percentiles, jobclass)
        raise LineUnsupportedError(
            "Unable to compute percentiles. getCdfRespT not available for this solver: "
            "SolverSSA records no per-job response times. Use SolverJMT for measured "
            "percentiles, or getPerctRespT(..., method='forktail') for the analytical "
            "fork-join tail.", error_id='LINE:unsupported:Analysis')

    # =========================================================================
    # Probability Methods
    # =========================================================================

    def _get_station_index(self, station) -> int:
        """Convert station argument to 0-based index."""
        if isinstance(station, (int, np.integer)):
            return int(station)
        # Assume it's a node/station object
        if hasattr(station, 'get_station_index0'):
            return station.get_station_index0()
        if hasattr(station, '_station_index'):
            return station._station_index
        if hasattr(station, 'station_index'):
            return station.station_index
        raise ValueError(f"Cannot convert {type(station)} to station index")

    def _get_target_state_for_station(self, ist: int) -> Optional[np.ndarray]:
        """Get the target state set for a station via setState()."""
        if self._sn is None:
            return None

        sn = self._sn
        if not hasattr(sn, 'state') or sn.state is None:
            return None

        # Get stateful index for this station
        if hasattr(sn, 'stationToStateful') and sn.stationToStateful is not None:
            stationToStateful = np.asarray(sn.stationToStateful).flatten().astype(int)
            if ist < len(stationToStateful):
                isf = stationToStateful[ist]
            else:
                isf = ist
        else:
            isf = ist

        # Get state for this stateful node
        if isinstance(sn.state, dict):
            # state is a dict keyed by stateful node
            for key, val in sn.state.items():
                idx = key._stateful_index if hasattr(key, '_stateful_index') else -1
                if idx == isf:
                    return np.atleast_1d(val).flatten()
            return None
        elif isinstance(sn.state, (list, np.ndarray)):
            if isf < len(sn.state) and sn.state[isf] is not None:
                return np.atleast_1d(sn.state[isf]).flatten()
        return None

    # ---- measured state occupancy -------------------------------------------
    # A state probability from a SIMULATOR is a measurement: the fraction of
    # simulated time the run spent in the state. The engine already keeps that,
    # as (uniqStates, pi), so the getters below read it.
    #
    # They used to fit a PRODUCT OF POISSON MARGINALS to the mean queue lengths
    # instead. That reports a distribution the run never observed: it assumes the
    # stations are independent, and a Poisson marginal puts mass on n > N, which
    # a closed network cannot reach. On statepr_allprobs_ps (2 jobs, Delay ->
    # PS -> PS/2) the fit gave getProbAggr 0.2617 against an exact 0.30769 and
    # getProbSysAggr 0.02397 against an exact 0.07692, the second wrong by 3.2x,
    # while the reference SSA measures 0.3089 and 0.0803.

    def _occupancy(self):
        """(uniqStates, pi): each state the run visited and the time it held it.

        Forces the SERIAL analyzer when the current result carries no occupancy.
        The `default` method runs the next-reaction engine where the model allows
        it, and NRM keeps no per-state time tally, so a state probability has
        nothing to read there. The reference does the same and says why:
        `options.method = 'serial'; % nrm does not support tran*`
        (@SolverSSA/sampleSysAggr.m).
        """
        if self._result is None:
            self._ensureAvgResults()
        if not getattr(self._result, 'uniqStates', None):
            prev = getattr(self.options, 'method', 'default')
            self.options.method = 'serial'
            self._result = None
            try:
                self.runAnalyzer()
            finally:
                self.options.method = prev
        states = getattr(self._result, 'uniqStates', None)
        pi = getattr(self._result, 'pi', None)
        if not states or pi is None or len(pi) == 0:
            raise RuntimeError(
                "SolverSSA state probabilities need the run's state occupancy, "
                "which the serial analyzer did not produce for this model.")
        return states, np.asarray(pi, dtype=float).ravel()

    @staticmethod
    def _row_matches(observed, target):
        """Compare two state rows that need not be the same width.

        A station's buffer row WIDENS as it holds more jobs and is RIGHT-aligned,
        so the shorter row is padded on its LEFT. Same rule as
        @SolverSSA/getProbSys.m, which left-pads sn.state before findrows.
        """
        obs = np.ravel(np.asarray(observed, dtype=float))
        tgt = np.ravel(np.asarray(target, dtype=float))
        w = max(obs.size, tgt.size)
        a = np.zeros(w); a[w - obs.size:] = obs
        b = np.zeros(w); b[w - tgt.size:] = tgt
        return bool(np.array_equal(a, b))

    def _marginal_of(self, ind: int, row) -> np.ndarray:
        """The per-class job counts of one raw state row at node `ind`."""
        from ...api.state.marginal import toMarginal
        _ni, nir, _sir, _kir = toMarginal(self._sn, int(ind),
                                          np.atleast_2d(np.ravel(np.asarray(row, dtype=float))))
        return np.ravel(np.asarray(nir, dtype=float))

    def _target_row_for_stateful(self, isf: int):
        """The state set on stateful node `isf`, or None when none was set."""
        sn = self._sn
        if sn is None or getattr(sn, 'state', None) is None:
            return None
        st = sn.state
        if isinstance(st, dict):
            for key, val in st.items():
                idx = key._stateful_index if hasattr(key, '_stateful_index') else -1
                if idx == isf:
                    return np.atleast_2d(val)[0]
            return None
        if isf < len(st) and st[isf] is not None:
            return np.atleast_2d(st[isf])[0]
        return None

    def _prob_stateful(self, isf: int, aggregate: bool) -> float:
        """Measured probability of the state set on one stateful node."""
        target = self._target_row_for_stateful(isf)
        if target is None:
            return 0.0
        states, pi = self._occupancy()
        if not aggregate:
            return float(sum(pi[k] for k in range(len(states))
                             if self._row_matches(states[k][isf], target)))
        ind = int(self._sn.statefulToNode[isf])
        tgt = self._marginal_of(ind, target)
        return float(sum(pi[k] for k in range(len(states))
                         if np.array_equal(self._marginal_of(ind, states[k][isf]), tgt)))

    def _prob_sys(self, aggregate: bool) -> float:
        """Measured probability of the JOINT state set across every stateful node.

        Joint, not a product of marginals: the stations of a closed network are
        dependent by construction, so multiplying their marginals answers a
        different model.
        """
        sn = self._sn
        if sn is None:
            return 0.0
        nsf = int(sn.nstateful)
        targets = [self._target_row_for_stateful(isf) for isf in range(nsf)]
        states, pi = self._occupancy()
        inds = [int(sn.statefulToNode[isf]) for isf in range(nsf)]
        if aggregate:
            tgts = [None if targets[isf] is None else self._marginal_of(inds[isf], targets[isf])
                    for isf in range(nsf)]
        total = 0.0
        for k in range(len(states)):
            hit = True
            for isf in range(nsf):
                if targets[isf] is None:
                    continue
                if aggregate:
                    if not np.array_equal(self._marginal_of(inds[isf], states[k][isf]), tgts[isf]):
                        hit = False
                        break
                elif not self._row_matches(states[k][isf], targets[isf]):
                    hit = False
                    break
            if hit:
                total += pi[k]
        return float(total)

    def getProb(self, station=None) -> float:
        """Get probability for the state set on a station.

        Returns the probability that the station is in the state that was
        set via setState(). Uses simulation statistics to estimate probability.

        Args:
            station: Station object or index (0-based).

        Returns:
            Probability (scalar float) for the specified state.
        """
        self._require_network_states('getProb')
        if self._result is None:
            self._ensureAvgResults()

        sn = self._sn
        if station is None:
            # Every station's own set state, in station order
            st2sf = np.asarray(sn.stationToStateful, dtype=int).ravel()
            return [self._prob_stateful(int(st2sf[i]), False)
                    for i in range(self._result.Q.shape[0])]

        ist = self._get_station_index(station)
        isf = int(np.asarray(sn.stationToStateful, dtype=int).ravel()[ist])
        return self._prob_stateful(isf, False)

    prob = getProb

    def getProbAggr(self, station, state=None) -> float:
        """Get aggregated state probability at station.

        Returns the probability that the station is in the aggregated state
        (per-class job counts) that was set via setState(), or in `state` when
        one is given, as in the reference's getProbAggr(node, state).

        Args:
            station: Station object or index (0-based).
            state: optional per-class job counts, e.g. [2, 1] for two class-1
                jobs and one class-2 job. It is NOT the node's encoded row.

        Returns:
            Probability (scalar float) for the specified aggregated state.
        """
        self._require_network_states('getProbAggr')
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import prob_via_jar
            st_a = None if state is None else [int(v) for v in np.ravel(np.asarray(state))]
            return prob_via_jar(self, 'prob-aggr', ist=station, kind='scalar', state=st_a)
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import _assert_default_state, prob_aggr_via_cpp
            # `-s ssa -a prob` reports every station's simulated occupancy of the
            # state the model carries, which the wire now carries too; the claim
            # that only `-a avg` exists under `-s ssa` predates that arm.
            _assert_default_state(self, 'getProbAggr')
            ist0 = station if isinstance(station, (int, np.integer)) else station.get_station_index0()
            node1 = None
            if state is not None:
                # a per-class count travels as --state-aggr, never as --state (the encoded row)
                node1 = int(np.asarray(self.model.getStruct().stationToNode, dtype=int).ravel()[int(ist0)]) + 1
            p = prob_aggr_via_cpp(self, node=node1, state_aggr=state)['probAggr']
            if not (0 <= int(ist0) < len(p)):
                raise ValueError("station index %r is outside 0..%d" % (ist0, len(p) - 1))
            return float(p[int(ist0)])
        # The AGGREGATE view collapses the service phases, so it is its own
        # match and not getProb's: two detailed states that differ only in which
        # phase a job is in are one aggregate state.
        ist = self._get_station_index(station)
        isf = int(np.asarray(self._sn.stationToStateful, dtype=int).ravel()[ist])
        if state is not None:
            return self._prob_aggr_counts(isf, state)
        return self._prob_stateful(isf, True)

    def _prob_aggr_counts(self, isf: int, counts) -> float:
        """Measured probability that stateful node `isf` holds the per-class job counts `counts`."""
        tgt = np.ravel(np.asarray(counts, dtype=float))
        nclasses = int(self._sn.nclasses)
        if tgt.size != nclasses:
            raise LineInputError("getProbAggr's state is one job count per class (%d), got %d values"
                                 % (nclasses, tgt.size), error_id='LINE:input:State')
        states, pi = self._occupancy()
        ind = int(self._sn.statefulToNode[isf])
        prob = float(sum(pi[k] for k in range(len(states))
                         if np.array_equal(self._marginal_of(ind, states[k][isf]), tgt)))
        if prob == 0.0:
            line_warning('getProbAggr', 'The state was not seen during the simulation.')
        return prob

    def getProbSys(self) -> float:
        """Get joint system state probability.

        Returns the probability that the entire system is in the state
        that was set via setState() on all stations, measured as the fraction of
        simulated time the run spent jointly in it.

        Returns:
            Joint probability (scalar float) for the system state.
        """
        self._require_network_states('getProbSys')
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import prob_via_jar
            return prob_via_jar(self, 'prob-sys', kind='scalar')
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import _assert_default_state, prob_sys_via_cpp
            _assert_default_state(self, 'getProbSys')
            return prob_sys_via_cpp(self)
        return self._prob_sys(False)

    def getProbSysAggr(self) -> float:
        """Get system-level aggregated joint probability.

        Returns the joint probability for the aggregated system state
        (per-class job counts at each station).

        Returns:
            Joint probability (scalar float) for the aggregated system state.
        """
        self._require_network_states('getProbSysAggr')
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import prob_via_jar
            return prob_via_jar(self, 'prob-sys-aggr', kind='scalar')
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import _assert_default_state, prob_aggr_via_cpp
            _assert_default_state(self, 'getProbSysAggr')
            return float(prob_aggr_via_cpp(self)['probSysAggr'])
        return self._prob_sys(True)

    def getTranCdfRespT(self, t_max: float = 10.0, n_points: int = 100) -> List[Dict]:
        """Not supported, as in the reference, whose base class raises."""
        raise LineUnsupportedError("getTranCdfRespT is not supported by SolverSSA", error_id='LINE:unsupported:Analysis')

    def getTranCdfPassT(self, *args, **kwargs) -> Dict:
        """Not supported, as in the reference, whose base class raises."""
        raise LineUnsupportedError("getTranCdfPassT is not supported by SolverSSA", error_id='LINE:unsupported:Analysis')

    # Aliases for new methods
    GetProb = getProb
    GetProbAggr = getProbAggr
    GetProbSys = getProbSys
    GetProbSysAggr = getProbSysAggr
    GetTranCdfRespT = getTranCdfRespT
    GetTranCdfPassT = getTranCdfPassT

    # =========================================================================
    # UNIFIED METRICS METHOD
    # =========================================================================


    # =========================================================================
    # CHAIN-LEVEL METHODS
    # =========================================================================

    def _get_chains(self) -> List[List[int]]:
        """Get chain-to-class mapping from network structure."""
        if hasattr(self._sn, 'chains') and self._sn.chains is not None:
            chains_arr = np.asarray(self._sn.chains)
            nchains = self._sn.nchains if hasattr(self._sn, 'nchains') else 1

            # Check if chains is 1D (class->chain mapping) or 2D (chain,class membership)
            if chains_arr.ndim == 1:
                # 1D format: chains[k] = c means class k belongs to chain c
                chains = [[] for _ in range(nchains)]
                for k in range(self._sn.nclasses):
                    c = int(chains_arr[k])
                    if 0 <= c < nchains:
                        chains[c].append(k)
                return chains if any(chains) else [[k for k in range(self._sn.nclasses)]]
            else:
                # 2D format: chains[c, k] > 0 means class k is in chain c
                chains = []
                for c in range(nchains):
                    chain_classes = []
                    for k in range(self._sn.nclasses):
                        if chains_arr[c, k] > 0:
                            chain_classes.append(k)
                    chains.append(chain_classes)
                return chains if chains else [[k for k in range(self._sn.nclasses)]]
        else:
            # Default: each class is its own chain
            return [[k] for k in range(self._sn.nclasses)]

    def getAvgQLenChain(self) -> np.ndarray:
        """Get average queue lengths aggregated by chain."""
        if self._result is None:
            self._ensureAvgResults()

        Q = self._result.Q
        chains = self._get_chains()
        nstations = Q.shape[0]
        nchains = len(chains)

        QN_chain = np.zeros((nstations, nchains))
        for c, chain_classes in enumerate(chains):
            if chain_classes:
                QN_chain[:, c] = np.sum(Q[:, chain_classes], axis=1)

        return QN_chain

    def getAvgUtilChain(self) -> np.ndarray:
        """Get average utilizations aggregated by chain."""
        if self._result is None:
            self._ensureAvgResults()

        U = self._result.U
        chains = self._get_chains()
        nstations = U.shape[0]
        nchains = len(chains)

        UN_chain = np.zeros((nstations, nchains))
        for c, chain_classes in enumerate(chains):
            if chain_classes:
                UN_chain[:, c] = np.sum(U[:, chain_classes], axis=1)

        return UN_chain

    def getAvgRespTChain(self) -> np.ndarray:
        """Get average response times aggregated by chain.

        Uses alpha-weighted sum matching MATLAB: RN(:,c) = sum(RNclass(:,inchain).*alpha(:,inchain),2)
        """
        if self._result is None:
            self._ensureAvgResults()

        R = self._result.R
        chains = self._get_chains()
        nstations = R.shape[0]
        nchains = len(chains)

        RN_chain = np.zeros((nstations, nchains))

        # Get alpha weights from sn_get_demands_chain
        if self._sn is not None:
            from ...api.sn.demands import sn_get_demands_chain
            demands = sn_get_demands_chain(self._sn)
            alpha = demands.alpha

            for c, chain_classes in enumerate(chains):
                if chain_classes:
                    # Weighted sum: sum(R[:, inchain] * alpha[:, inchain], axis=1)
                    RN_chain[:, c] = np.sum(R[:, chain_classes] * alpha[:, chain_classes], axis=1)
            # Clean up tiny values (numerical noise) to exactly 0
            RN_chain[np.abs(RN_chain) < 1e-10] = 0.0
            return RN_chain

        # Fallback: use simple mean if alpha computation fails
        for c, chain_classes in enumerate(chains):
            if chain_classes:
                RN_chain[:, c] = np.mean(R[:, chain_classes], axis=1)

        # Clean up tiny values (numerical noise) to exactly 0
        RN_chain[np.abs(RN_chain) < 1e-10] = 0.0
        return RN_chain

    def getAvgResidTChain(self) -> np.ndarray:
        """Get average residence times aggregated by chain."""
        return self.getAvgRespTChain()

    def getAvgTputChain(self) -> np.ndarray:
        """Get average throughputs aggregated by chain."""
        if self._result is None:
            self._ensureAvgResults()

        T = self._result.T
        if T.ndim == 1:
            T = T.reshape(1, -1)

        chains = self._get_chains()
        nstations = self._result.Q.shape[0]
        nchains = len(chains)

        TN_chain = np.zeros((nstations, nchains))
        for c, chain_classes in enumerate(chains):
            if chain_classes:
                if T.shape[0] == nstations:
                    TN_chain[:, c] = np.sum(T[:, chain_classes], axis=1)
                else:
                    TN_chain[:, c] = np.sum(T[0, chain_classes])

        return TN_chain

    def getAvgArvRChain(self) -> np.ndarray:
        """Get average arrival rates aggregated by chain."""
        return self.getAvgTputChain()

    def getAvgChain(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Get all average metrics aggregated by chain.

        Returns:
            Tuple of (QN, UN, RN, WN, AN, TN) aggregated by chain
        """
        self._require_network_model('getAvgChain')
        QN = self.getAvgQLenChain()
        UN = self.getAvgUtilChain()
        RN = self.getAvgRespTChain()
        WN = self.getAvgResidTChain()
        AN = self.getAvgArvRChain()
        TN = self.getAvgTputChain()
        return QN, UN, RN, WN, AN, TN

    def getAvgChainTable(self) -> pd.DataFrame:
        """Get average metrics by chain as DataFrame."""
        QN, UN, RN, WN, AN, TN = self.getAvgChain()

        nstations, nchains = QN.shape

        raw_station_names = self.station_names if hasattr(self, 'station_names') else [f'Station{i}' for i in range(nstations)]
        station_names = [raw_station_names[i] if i < len(raw_station_names) else f'Station{i}' for i in range(nstations)]
        chain_names = [f'Chain{c + 1}' for c in range(nchains)]

        from ..base import build_avg_table
        from line_solver.indexed_table import IndexedTable
        df = build_avg_table(
            station_names, chain_names, QN, UN, RN, WN, AN, TN,
            col0_name='Station', col1_name='Chain', drop_empty=False,
        )
        return IndexedTable(df, copy=False)

    # =========================================================================
    # NODE-LEVEL METHODS
    # =========================================================================

    def getAvgNode(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Get average metrics per node.

        Unlike getAvg() which returns station-level metrics, this method
        returns node-level metrics including non-station nodes (e.g., Cache).
        For Cache nodes, hit/miss class throughputs are computed using
        actual hit/miss probabilities.

        Returns:
            Tuple of (QNn, UNn, RNn, WNn, ANn, TNn) - node-level metrics
        """
        self._require_network_model('getAvgNode')
        from ...api.sn.getters import sn_get_node_arvr_from_tput, sn_get_node_tput_from_tput

        if self._result is None:
            self._ensureAvgResults()

        sn = self._sn
        I = sn.nnodes
        M = sn.nstations
        R = sn.nclasses

        # Get station-level metrics
        QN = self._result.Q
        UN = self._result.U
        RN = self._result.R
        TN = self._result.T
        # Pass None for AN if not available or all zeros, so sn_get_node_arvr_from_tput computes it
        AN = None
        if hasattr(self._result, 'A') and self._result.A is not None:
            if np.any(self._result.A > 0):
                AN = self._result.A

        # Matches MATLAB solver_ssa_analyzer_serial.m:137; store actual
        # probs to preserve across the chain refresh below.
        actual_probs = {}  # {ind: (actualhitprob, actualmissprob)}
        if sn.nodeparam is not None:
            for ind in range(I):
                if sn.nodetype is not None and ind < len(sn.nodetype):
                    if sn.nodetype[ind] == NodeType.CACHE and ind in sn.nodeparam:
                        cache_param = sn.nodeparam[ind]

                        # Check if actualhitprob was already computed by runAnalyzer
                        # If so, preserve it (matches CTMC's guard for pre-computed values)
                        existing_hitprob = getattr(cache_param, 'actualhitprob', None)
                        if existing_hitprob is not None and np.any(existing_hitprob > 0):
                            existing_missprob = getattr(cache_param, 'actualmissprob', np.zeros_like(existing_hitprob))
                            existing_latency = getattr(cache_param, 'actualresidt', None)
                            existing_delayed = getattr(cache_param, 'actualdelayedhitprob', None)
                            # If the simulator post-processed hit/miss but did
                            # not compute latency/phi, derive them from TN/QN now.
                            if existing_latency is None or existing_delayed is None:
                                lat_pair = self._compute_retrieval_latency_ssa(
                                    sn, cache_param, ind, TN, QN)
                                if lat_pair is not None:
                                    if existing_latency is None and lat_pair[0] is not None:
                                        existing_latency = lat_pair[0]
                                        cache_param.actualresidt = existing_latency
                                    if existing_delayed is None and lat_pair[1] is not None:
                                        existing_delayed = lat_pair[1]
                                        cache_param.actualdelayedhitprob = existing_delayed
                            actual_probs[ind] = (existing_hitprob.copy(),
                                                 existing_missprob.copy(),
                                                 existing_latency,
                                                 existing_delayed)
                            if hasattr(self, 'model') and hasattr(self.model, '_nodes'):
                                cache_node_obj = self.model._nodes[ind]
                                if hasattr(cache_node_obj, 'set_result_hit_prob'):
                                    cache_node_obj.set_result_hit_prob(existing_hitprob)
                                if hasattr(cache_node_obj, 'set_result_miss_prob'):
                                    cache_node_obj.set_result_miss_prob(existing_missprob)
                                if (existing_latency is not None and
                                        hasattr(cache_node_obj, 'set_result_residt')):
                                    cache_node_obj.set_result_residt(existing_latency)
                                if (existing_delayed is not None and
                                        hasattr(cache_node_obj, 'set_result_delayed_hit_prob')):
                                    cache_node_obj.set_result_delayed_hit_prob(existing_delayed)
                            continue

                        hitclass = getattr(cache_param, 'hitclass', np.array([]))
                        missclass = getattr(cache_param, 'missclass', np.array([]))
                        nclasses = len(hitclass) if hasattr(hitclass, '__len__') else R

                        # Get the stateful index for this cache node
                        isf = int(sn.nodeToStateful[ind]) if sn.nodeToStateful is not None and ind < len(sn.nodeToStateful) else -1
                        # Get the station index for throughput lookup
                        ist = int(sn.nodeToStation[ind]) if hasattr(sn, 'nodeToStation') and sn.nodeToStation is not None and ind < len(sn.nodeToStation) else -1

                        cache_param.actualhitprob = np.zeros(nclasses)
                        cache_param.actualmissprob = np.zeros(nclasses)

                        for k in range(nclasses):
                            h = int(hitclass[k]) if k < len(hitclass) else -1
                            m = int(missclass[k]) if k < len(missclass) else -1
                            if h >= 0 and m >= 0:
                                # Compute actual hit/miss probs from simulation throughputs
                                # Use throughput at this station for hit and miss classes
                                if ist >= 0 and ist < TN.shape[0] and h < TN.shape[1] and m < TN.shape[1]:
                                    t_hit = TN[ist, h]
                                    t_miss = TN[ist, m]
                                    t_total = t_hit + t_miss
                                    if t_total > 0:
                                        cache_param.actualhitprob[k] = t_hit / t_total
                                        cache_param.actualmissprob[k] = t_miss / t_total
                                    else:
                                        # Fallback to NaN if no throughput (matches MATLAB line 134)
                                        cache_param.actualhitprob[k] = np.nan
                                        cache_param.actualmissprob[k] = np.nan

                        # see _kb/06-solver-catalog.md (SSA: "Warmup discard,
                        # and cache hit/miss accounting") -- python-only Eq. 8/4
                        latencies, delayed = self._compute_retrieval_latency_ssa(
                            sn, cache_param, ind, TN, QN)
                        if latencies is not None:
                            cache_param.actualresidt = latencies
                        if delayed is not None:
                            cache_param.actualdelayedhitprob = delayed

                        # Store for restoration after chain refresh
                        actual_probs[ind] = (cache_param.actualhitprob.copy(),
                                             cache_param.actualmissprob.copy(),
                                             latencies,
                                             delayed)

                        # Set result on Cache node in model
                        if hasattr(self, 'model') and hasattr(self.model, '_nodes'):
                            cache_node = self.model._nodes[ind]
                            if hasattr(cache_node, 'set_result_hit_prob'):
                                cache_node.set_result_hit_prob(cache_param.actualhitprob)
                            if hasattr(cache_node, 'set_result_miss_prob'):
                                cache_node.set_result_miss_prob(cache_param.actualmissprob)
                            if (latencies is not None and
                                    hasattr(cache_node, 'set_result_residt')):
                                cache_node.set_result_residt(latencies)
                            if (delayed is not None and
                                    hasattr(cache_node, 'set_result_delayed_hit_prob')):
                                cache_node.set_result_delayed_hit_prob(delayed)

            # After setting actual hit/miss probs, refresh chains to recompute visits
            # This matches MATLAB's behavior in SSA.runAnalyzer (lines 108-111)
            if hasattr(self, 'model') and hasattr(self.model, '_refresh_chains'):
                self.model._refresh_chains()
                self.model._refresh_fork_join_visits()
                # Update sn with refreshed structure
                if hasattr(self.model, '_sn'):
                    sn = self.model._sn
                    self._sn = sn
                    # Restore actual hit/miss probs that were computed from simulation
                    if sn.nodeparam is not None:
                        for ind, entry in actual_probs.items():
                            if ind not in sn.nodeparam:
                                continue
                            # Tuple is (ahp, amp, [latency, [delayed]])
                            ahp = entry[0]
                            amp = entry[1]
                            lat = entry[2] if len(entry) > 2 else None
                            dly = entry[3] if len(entry) > 3 else None
                            sn.nodeparam[ind].actualhitprob = ahp
                            sn.nodeparam[ind].actualmissprob = amp
                            if lat is not None:
                                sn.nodeparam[ind].actualresidt = lat
                            if dly is not None:
                                sn.nodeparam[ind].actualdelayedhitprob = dly

        # Compute station-level ResidT from RespT using visit ratios
        # This matches MATLAB's getAvgNode which calls getAvg first (getAvg computes WN)
        from ...api.sn.transforms import sn_get_residt_from_respt
        WN = sn_get_residt_from_respt(sn, RN, None)

        # Create TH (throughput handle)
        TH = np.zeros_like(TN)
        TH[TN > 0] = 1.0

        # Compute node arrival rates and throughputs
        ANn = sn_get_node_arvr_from_tput(sn, TN, TH, AN)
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
                WNn[ind, :] = WN[ist, :]

        return QNn, UNn, RNn, WNn, ANn, TNn

    def getAvgNodeTable(self) -> pd.DataFrame:
        """
        Get average metrics by node as DataFrame.

        Returns node-based results (one row per node per class) including
        non-station nodes like Cache. For Cache nodes, hit/miss class
        throughputs are computed using actual hit/miss probabilities.

        Returns:
            pandas.DataFrame with columns: Node, JobClass, QLen, Util, RespT, ResidT, ArvR, Tput
        """
        QNn, UNn, RNn, WNn, ANn, TNn = self.getAvgNode()

        sn = self._sn
        from ..cache_table import retrieval_hidden_classes
        from ..base import build_node_avg_table
        hidden = retrieval_hidden_classes(sn)
        df = build_node_avg_table(sn, self.class_names, QNn, UNn, RNn, WNn, ANn, TNn, hidden=hidden)

        if not self._table_silent:
            print(df.to_string(index=False))

        return df

    def getAvgCacheTable(self) -> pd.DataFrame:
        """Detailed per-class cache performance metrics (see cache_table)."""
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import cache_table_via_jar
            return cache_table_via_jar(self)
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import cache_table_via_cpp
            return cache_table_via_cpp(self)
        from ..cache_table import build_cache_avg_table
        return build_cache_avg_table(self)

    get_avg_cache_table = getAvgCacheTable
    avg_cache_table = getAvgCacheTable

    def getAvgItemTable(self) -> pd.DataFrame:
        """Item-level cache occupancy table (see cache_table)."""
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import item_table_via_jar
            return item_table_via_jar(self)
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import item_table_via_cpp
            return item_table_via_cpp(self)
        from ..cache_table import build_item_avg_table
        return build_item_avg_table(self)

    get_avg_item_table = getAvgItemTable
    avg_item_table = getAvgItemTable

    def getTranAvg(self, *args):
        """Estimate time-dependent QLen, Util and Tput from independent SSA paths."""
        from ...constants import TranResult
        from copy import copy, deepcopy
        from ...api.sn.fluid_places import sn_has_fluid_places

        self._require_network_model('getTranAvg')
        span = np.asarray(self.options.timespan, dtype=float).ravel()
        if span.size != 2 or not np.all(np.isfinite(span)) or not 0 <= span[0] < span[1]:
            raise LineInputError('SSA getTranAvg requires a finite timespan [t0, t1] with 0 <= t0 < t1.',
                                 error_id='LINE:input:Option')
        if str(self.options.method).lower().removeprefix('ssa.') in ('mlmc', 'tstep'):
            raise LineUnsupportedError('SSA getTranAvg requires an event-driven method.',
                                       error_id='LINE:unsupported:Method')
        if self.options.lang == 'java':
            from ..jar_dispatch import tran_avg_via_jar
            return tran_avg_via_jar(self)
        if self.options.lang == 'cpp':
            from ..cpp_dispatch import tran_avg_via_cpp
            return tran_avg_via_cpp(self)

        step = self.options.timestep
        grid = np.linspace(*span, 101)
        if step is not None and np.isfinite(step) and step > 0:
            points = np.arange(span[0], span[1], step)
            grid = np.r_[points[points < span[1]], span[1]]
        worker = copy(self)
        worker.options = copy(self.options)
        worker.options.method = 'serial'
        worker.options.record_events = False
        worker.options.record_syspath = False
        worker.options.confint = False
        worker._sn = deepcopy(self._sn)
        nodes = np.ravel(worker._sn.nodetype)
        if any(n in (NodeType.FORK, NodeType.JOIN) for n in nodes) or sn_has_fluid_places(worker._sn):
            raise LineUnsupportedError('SSA getTranAvg requires a serial trajectory without fork-join or fluid places.',
                                       error_id='LINE:unsupported:Structure')
        mean = worker.runAnalyzer(_transient_grid=grid)
        return tuple([[TranResult(grid.copy(), metric[:, i, k].copy())
                       for k in range(mean.shape[3])] for i in range(mean.shape[2])]
                     for metric in mean)

    get_tran_avg = getTranAvg
    tran_avg = getTranAvg

    def getAvgSys(self) -> Tuple[np.ndarray, np.ndarray]:
        """Get system-level average metrics.

        Returns:
            Tuple of (R, T) where R is system response time and T is system throughput
        """
        R = self.getAvgSysRespT()
        T = self.getAvgSysTput()
        return R, T

    getAvgSysTable = NetworkSolver.getAvgSysTable  # chain-level shared layout

    # =========================================================================
    # Additional Sampling Methods
    # =========================================================================

    def sampleSysAggr(self, numEvents: int = None) -> 'SamplePath':
        """The system sample path with per-class job counts; see `sampleSys`."""
        return self.sampleSys(numEvents, aggregate=True)

    # =========================================================================
    # Introspection Methods
    # =========================================================================

    def listValidMethods(self) -> List[str]:
        """List valid solution methods.

        Returns:
            List of valid method names:
            - 'default', 'serial', 'ssa': Serial Gillespie simulation
            - 'nrm': Next Reaction Method
            - 'parallel', 'para', 'pana': Parallel simulation with multiple replicas
        """
        # the names and their order are this solver's row of the method registry
        # (doc/line-methods.json, line_solver.solvers.method_registry)
        from line_solver.solvers import method_registry
        return method_registry.methods('SSA')

    def isStochasticMethod(self, method):
        """All SSA methods are stochastic simulation."""
        return True

    is_stochastic_method = isStochasticMethod

    def getMethodFeatureSet(self, method):
        if method.lower().removeprefix('ssa.') == 'mlmc':
            from ...api.solvers.ssa.mlmc import ALLOWED
            return set(ALLOWED)
        if method.lower().removeprefix('ssa.') == 'tstep':
            from ...api.solvers.ssa.tstep import ssa_tstep_feature_set
            return ssa_tstep_feature_set()
        return super().getMethodFeatureSet(method)

    get_method_feature_set = getMethodFeatureSet

    def supportsModelMethod(self, method):
        """The fork-join model class, which EVERY SSA method has to clear.

        runAnalyzer tag-augments a fork-join model through
        ``ModelAdapter.fjtag``, whose first act is ``sn_fj_validate``, so a model
        that validator refuses is refused whichever method was asked for. The
        featset cannot state it -- Fork and Join are declared, and the rules are
        about how they are WIRED (the pairing, the join strategy, the tasks per
        link, whether an open class is routed through the fork) -- so it is
        structural, and it is the validator's own body of rules rather than a
        copy of them.

        Without it the report offered every ssa.* row on a fork-join model whose
        Join names no fork, and each one then raised; SolverCTMC gates on the
        same predicate for the same reason. Mirrors MATLAB
        @SolverSSA/supportsModelMethod.
        """
        if self._lal_composition:
            name = str(method).lower().removeprefix('ssa.')
            snapshot = self.model._model()
            if any(a.discrete for a in snapshot.agents.values()):
                return False, ('SolverSSA simulates continuous time; a discrete-time composition (MarkovChain) '
                               'has no holding times to sample.')
            if name == 'nrm':
                from ...lal.core import model_features
                features = model_features(snapshot)
                if features:
                    return False, ('the next-reaction method supports timed hand-declared agents only; the '
                                   f'composition uses {", ".join(sorted(features))} actions (use serial).')
            if name in ('default', 'serial', 'ssa', 'nrm'):
                return True, None
            return False, 'LAL compositions support serial SSA and NRM only.'
        if method.lower().removeprefix('ssa.') == 'mlmc':
            from ...api.solvers.ssa.mlmc import network_problem
            try:
                network_problem(self.model)
                return True, ''
            except ValueError as exc:
                return False, str(exc)
        ok, reason = super().supportsModelMethod(method)
        model = getattr(self, 'model', None)
        if ok and model is not None and hasattr(model, 'getStruct'):
            from ...api.fjnative import sn_fj_supports
            ok, reason = sn_fj_supports(model.getStruct())
        if ok and model is not None and hasattr(model, 'getStruct'):
            # the impatience laws the state machinery serves, shared with SolverCTMC
            from ...api.solvers.ctmc.state_supports import solver_ctmc_state_supports
            ok, reason = solver_ctmc_state_supports(model.getStruct(), 'SolverSSA')
        # 'nrm' TAKES ALMOST NO GATE IN THIS PORT, and that is a statement about this
        # engine rather than an omission. MATLAB refuses an explicit 'nrm' only
        # on a scheduling policy the reaction network has no form for
        # (solver_ssa_analyzer_nrm.m:24), the JAR on that plus phase-type service
        # at a preemptive station, and C++ on all six of its checks because its
        # NRM has no fallback arm at all. This port's handler falls back to the
        # serial engine for EVERY one of the six (api/solvers/ssa/handler.py,
        # method == 'nrm'), so an explicit request always returns an answer and
        # withdrawing the row here would refuse a run that succeeds.
        # ``nrm_supports`` states the same six conditions for a caller that wants
        # to know which engine will actually run. A marking-dependent firing rate
        # is no exception: the NRM SPN runner serves it under an explicit 'nrm'
        # (2026-12-07), so no row is withdrawn for it.
        # A fluid Petri net has one engine, the NRM Petri runner, so 'serial' is withdrawn and every other method is
        # bound by that runner's reach.
        if ok and model is not None and hasattr(model, 'getStruct'):
            from ...api.solvers.ssa.nrm import ssa_fluid_refusal
            ok, reason = ssa_fluid_refusal(model.getStruct(), method.lower().removeprefix('ssa.'))
        # The 'tstep' rules the featset cannot state (one class per FCFS/SIRO
        # station, finite positive rates, finite servers): ssa_tstep_refusal.
        if ok and model is not None and hasattr(model, 'getStruct') \
                and method.lower().removeprefix('ssa.') == 'tstep':
            from ...api.solvers.ssa.tstep import ssa_tstep_refusal
            ok, reason = ssa_tstep_refusal(model.getStruct())
        return ok, reason

    supports_model_method = supportsModelMethod

    @staticmethod
    def getFeatureSet() -> set:
        """Get supported features.

        The native SSA solver now drives the same ``State.afterEvent`` machinery
        as the CTMC solver, so its capability set mirrors CTMC's (plus PAS).
        """
        return {
            'Source', 'Sink',
            'ClassSwitch', 'Delay', 'DelayStation', 'Queue', 'Router',
            'MAP', 'APH', 'MMPP2', 'MMAP', 'MPH', 'PH', 'Coxian', 'Cox2', 'Erlang', 'Exp', 'HyperExp',
            'Det', 'Gamma', 'Weibull', 'LogLogistic', 'MassAtOrigin', 'Lognormal', 'Pareto', 'Uniform',
            'StatelessClassSwitcher', 'InfiniteServer', 'SharedServer', 'Buffer', 'Dispatcher',
            # see _kb/06-solver-catalog.md (SSA: "the NRM engine now supports
            # finite capacity regions directly")
            'Region',
            'Cache', 'CacheClassSwitcher', 'CacheRetrieval',
            'Server', 'JobSink', 'RandomSource', 'ServiceTunnel',
            'SchedStrategy_INF', 'SchedStrategy_PS',
            'SchedStrategy_DPS', 'SchedStrategy_GPS',
            'SchedStrategy_SIRO', 'SchedStrategy_SEPT',
            'SchedStrategy_LEPT', 'SchedStrategy_FCFS',
            'SchedStrategy_HOL', 'SchedStrategy_LCFS',
            'SchedStrategy_LCFSPR', 'SchedStrategy_LCFSPRPRIO', 'SchedStrategy_FCFSPRPRIO',
            # The rest of the preempt family and LCFS with priorities: the serial engine
            # drives the same after_event_station arms SolverCTMC declares; the NRM has
            # no reaction form for them (_ALLOWED_SCHED) and hands them to serial.
            'SchedStrategy_LCFSPI', 'SchedStrategy_FCFSPR', 'SchedStrategy_FCFSPI',
            'SchedStrategy_LCFSPIPRIO', 'SchedStrategy_FCFSPIPRIO', 'SchedStrategy_LCFSPRIO',
            'SchedStrategy_PSPRIO', 'SchedStrategy_DPSPRIO', 'SchedStrategy_GPSPRIO',
            'SchedStrategy_PAS', 'SchedStrategy_OI', 'SchedStrategy_FCFM', 'SchedStrategy_LPS', 'SchedStrategy_EXT',
            'SchedStrategy_POLLING',
            'SchedStrategy_RR',  # serial engine only (round_robin.py); the NRM hands it over
            'RoutingStrategy_RROBIN', 'RoutingStrategy_WRROBIN',
            'RoutingStrategy_JSQ', 'RoutingStrategy_SQ', 'RoutingStrategy_SDR',
            'RoutingStrategy_PROB', 'RoutingStrategy_RAND',
            'ReplacementStrategy_RR', 'ReplacementStrategy_FIFO', 'ReplacementStrategy_SFIFO', 'ReplacementStrategy_LRU',
            'ReplacementStrategy_HLRU', 'ReplacementStrategy_CLIMB', 'ReplacementStrategy_QLRU',
            'ClosedClass', 'SelfLoopingClass', 'OpenClass', 'Replayer',
            'OpenSignal', 'ClosedSignal',
            'SignalType_NEGATIVE', 'SignalType_CATASTROPHE',
            # Synchronous calls: the serial engine drives the same REPLY arm of
            # after_event_station as SolverCTMC; the NRM has none (_reply_nrm_ok).
            'SignalType_REPLY',
            'SignalBatchRemoval', 'SignalRemovalPolicy',
            'Place', 'Transition', 'Linkage', 'Enabling', 'Inhibiting', 'Timing', 'Firing', 'Storage',
            # Fluid places, flows, guards, impulses and level-dependent rates:
            # a PDMP on the NRM Petri runner only (ssa_fluid_refusal).
            'FluidPlace',
            # Fork-join, on the TAG-AUGMENTED copy runAnalyzer builds through
            # ModelAdapter.fjtag, exactly as SolverCTMC does. MATLAB, the JAR and
            # C++ have always declared these four; this port alone omitted them,
            # so the ssa family never appeared on a fork-join model it solves --
            # measured against the exact chain on a symmetric closed fork-join.
            # The wiring rules the names cannot state (the pairing, the join
            # strategy, an open class through the fork) are gated structurally in
            # supportsModelMethod, against sn_fj_validate's own body of rules.
            'Fork', 'Join', 'Forker', 'Joiner',
            'Balking', 'Reneging', 'Retrial',
            'RetrialNonPersistent', 'OrbitalSearch',
            'LoadDependence',
            'ClassDependence',
            'JointDependence',
            'GlobalDependence',
            # c-server stations and binding buffers are both State constructs
            # the sampler carries directly: a job that finds no room blocks in a
            # closed model and is dropped in an open one.
            'MultiServer', 'FiniteCapacity',
            # polling extensions: the serial engine fires after_event_station
            # with the api.state.polling controller; the nrm engine refuses them
            'PollingTable', 'PollingOrder', 'PollingTimer',
        }

    @staticmethod
    def supports(model) -> bool:
        """Check if model is supported.

        Mirrors MATLAB SolverSSA.supports: gates the model's used language
        features against getFeatureSet(). This previously checked only the
        station and class counts, so it accepted every model regardless of the
        features it used. Struct-like inputs without a feature registry fall
        back to a structural sanity check.
        """
        from ...lal.builder import Composition
        if isinstance(model, Composition):
            return True
        if hasattr(model, 'get_used_lang_features') or hasattr(model, 'getUsedLangFeatures'):
            from ..base import SolverFeatureSet
            feat_used = (model.get_used_lang_features()
                         if hasattr(model, 'get_used_lang_features')
                         else model.getUsedLangFeatures())
            feat_supported = SolverFeatureSet()
            feat_supported.set_true(list(SolverSSA.getFeatureSet()))
            return SolverFeatureSet.supports(feat_supported, feat_used)
        if hasattr(model, 'nstations'):
            nstations = model.nstations
        elif hasattr(model, 'getNumberOfStations'):
            nstations = model.getNumberOfStations()
        else:
            return False

        if hasattr(model, 'nclasses'):
            nclasses = model.nclasses
        elif hasattr(model, 'getNumberOfClasses'):
            nclasses = model.getNumberOfClasses()
        else:
            return False

        return nstations > 0 and nclasses > 0

    @staticmethod
    def defaultOptions() -> OptionsDict:
        """Get default solver options."""
        return OptionsDict({
            'method': 'default',
            'tol': 1e-4,
            'samples': 10000,
            'seed': 0,
            'cutoff': float('inf'),
            'confidence_level': 0.95,
            'verbose': default_verbose(),
            'config': OptionsDict(),  # as every MATLAB/JAR options object: options.config['symbolic'] = ...
        })

    GetAvg = getAvg
    GetAvgTable = getAvgTable
    GetAvgQLen = getAvgQLen
    GetAvgUtil = getAvgUtil
    GetAvgRespT = getAvgRespT
    GetAvgResidT = getAvgResidT
    GetAvgWaitT = getAvgWaitT
    GetAvgTput = getAvgTput
    GetAvgArvR = getAvgArvR
    GetAvgSysRespT = getAvgSysRespT
    GetAvgSysTput = getAvgSysTput
    GetCdfRespT = getCdfRespT
    GetPerctRespT = getPerctRespT
    ListValidMethods = listValidMethods
    GetFeatureSet = getFeatureSet
    Supports = supports
    DefaultOptions = defaultOptions
    default_options = defaultOptions

    # Chain-level aliases
    GetAvgChain = getAvgChain
    GetAvgChainTable = getAvgChainTable
    GetAvgQLenChain = getAvgQLenChain
    GetAvgUtilChain = getAvgUtilChain
    GetAvgRespTChain = getAvgRespTChain
    GetAvgResidTChain = getAvgResidTChain
    GetAvgTputChain = getAvgTputChain
    GetAvgArvRChain = getAvgArvRChain

    # Node-level aliases
    GetAvgNode = getAvgNode
    GetAvgNodeTable = getAvgNodeTable
    GetAvgSys = getAvgSys
    GetAvgSysTable = getAvgSysTable
    GetTranAvg = getTranAvg

    # Sampling aliases
    SampleSysAggr = sampleSysAggr

    # Short aliases (MATLAB compatibility)
    aT = getAvgTable
    aNT = getAvgNodeTable
    aCT = getAvgChainTable
    aST = getAvgSysTable
    avgT = getAvgTable
    nodeAvgT = getAvgNodeTable
    chainAvgT = getAvgChainTable
    sysAvgT = getAvgSysTable
    avg_chain_table = getAvgChainTable
    avg_sys_table = getAvgSysTable
    avg_node_table = getAvgNodeTable


__all__ = ['SolverSSA', 'SolverSSAOptions']


def ssa_retrieval_latency(sn, cache_param, cache_ind, TN, QN, pi, uniq):
    """
    Retrieval-system expected latency (eq. latency tot), by Little's law
    over the retrieval sub-system, as SolverCTMC computes it from the
    stationary vector and MATLAB solver_ssa_analyzer_serial from the path:

        Z_k = (inflight_k + d_k) / (hit_k + delayed_k + miss_k)

    inflight_k is the mean number of in-flight fetches of read class k (the
    network population of its retrieval classes, from QN), d_k the time
    average of the secondary requests merged onto them (block B of the
    cache local state, read off the visited states and their occupancy
    pi), and the denominator the total read rate of class k (a hit waits
    zero). PI and UNIQ are the visited states and their occupancy of one
    serial run (its result's ``pi`` and ``uniqStates``), so a parallel
    replication reads its own. Returns (latencies, None), all-NaN when no read
    request reached the cache or no state occupancy was recorded (the NRM
    integrates block B in its own loop, api/solvers/ssa/nrm.py), and
    (None, None) when the cache has no retrieval system.
    """
    K = sn.nclasses
    rpc = getattr(cache_param, 'retrieval_classes', None)
    rsqi = getattr(cache_param, 'retrieval_system_queue_indices', None)
    if rpc is None or rsqi is None:
        return None, None
    rpc_arr = np.atleast_2d(np.asarray(rpc))
    if rpc_arr.size == 0 or rpc_arr.shape[1] == 0:
        return None, None
    lat = np.full(K, np.nan)
    if not (isinstance(rsqi, dict) and any(rsqi.get(k) for k in range(K))):
        return lat, None
    if pi is None or uniq is None or len(uniq) == 0:
        # Only the serial engine records the visited states the block-B
        # time average is read from.
        line_warning('solver_ssa_analyzer_serial',
                     'Retrieval-system expected latency needs the serial '
                     'engine\'s state occupancy; reporting NaN.')
        return lat, None
    from ...api.state.ctmc_ssg import cache_retrieval_class_map
    _rc_list, _rc_items, rc_orig = cache_retrieval_class_map(sn, cache_ind)
    nrc = len(rc_orig)
    isf = int(np.asarray(sn.nodeToStateful).ravel()[cache_ind])
    # block B trails the cache local row, one column per retrieval class
    dclass = np.zeros(K)
    pi = np.asarray(pi, dtype=float).ravel()
    for s in range(min(len(uniq), pi.size)):
        if pi[s] == 0.0:
            continue
        row = np.asarray(uniq[s][isf], dtype=float).ravel()
        boff = row.size - nrc
        for j in range(nrc):
            if 0 <= rc_orig[j] < K:
                dclass[rc_orig[j]] += pi[s] * row[boff + j]
    inflight = np.zeros(K)
    QN = np.asarray(QN, dtype=float)
    for c in range(min(rpc_arr.shape[1], K)):
        for i in range(rpc_arr.shape[0]):
            rc = int(rpc_arr[i, c])
            if 0 <= rc < QN.shape[1]:
                inflight[c] += float(np.sum(QN[:, rc]))
    hitclass = np.atleast_1d(np.asarray(getattr(cache_param, 'hitclass', []))).ravel()
    missclass = np.atleast_1d(np.asarray(getattr(cache_param, 'missclass', []))).ravel()
    TNn = None
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    for k in range(K):
        if not rsqi.get(k):
            continue
        h = int(hitclass[k]) if k < hitclass.size else -1
        m = int(missclass[k]) if k < missclass.size else -1
        # The total read rate of class k: an open read class reads its Source
        # throughput, a closed one the cache departures in the hit and miss
        # classes (delayed hits depart in the hit class), as the cache table
        # reads ArvR.
        read_rate = 0.0
        if k < njobs.size and np.isinf(njobs[k]):
            for ist in range(sn.nstations):
                ind = int(np.asarray(sn.stationToNode).ravel()[ist])
                if sn.nodetype[ind] == NodeType.SOURCE and k < TN.shape[1]:
                    read_rate += float(TN[ist, k])
        else:
            if TNn is None:
                from ...api.sn.getters import sn_get_node_arvr_from_tput, sn_get_node_tput_from_tput
                TH = np.zeros_like(TN)
                TH[TN > 0] = 1.0
                ANn = sn_get_node_arvr_from_tput(sn, TN, TH, None)
                TNn = sn_get_node_tput_from_tput(sn, TN, TH, ANn)
            if h >= 0:
                read_rate += float(TNn[cache_ind, h])
            if m >= 0:
                read_rate += float(TNn[cache_ind, m])
        if read_rate > GlobalConstants.Zero:
            lat[k] = (inflight[k] + dclass[k]) / read_rate
        else:
            line_warning('solver_ssa_analyzer_serial',
                         'Cache receives no read requests; reporting NaN expected latency.')
    return lat, None

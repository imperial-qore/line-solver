"""Agent-based (RCAT) solver.

Solves a network by the Reversed Compound Agent Theorem: every (station, class)
pair becomes an isolated agent, and the agents are coupled ONLY through the
reversed rates of the synchronizing actions. Agent k carries

    Q_k(x) = L_k + sum_{c passive at k} x_c Pb_c

and publishes, for every action it is active on, a scalar read off its own
stationary vector. The fixed point over that scalar vector is the whole
analysis, which is why it parallelises exactly rather than approximately -- see
:mod:`line_solver.solvers.solver_ag.exec_backend`.

Methods: ``inap``, ``inaprc``, ``inapinf``, and the vestigial ``exact`` alias
which warns and falls back to ``inap``. Per Marin, Rota Bulo and Balsamo, "A
Numerical Algorithm for the Decomposition of Cooperating Structured Markov
Processes", MASCOTS 2012.

These methods used to live in SolverMAM. They are the only algorithms in LINE
that read ``sn.issignal``, so the G-network feature names belong here and to no
other solver.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from .algorithms import (
    AGResult,
    INAPAlgorithm,
    INAPRCAlgorithm,
    INAPInfAlgorithm,
)
from ..avg_results import AvgResultsMixin
from ..base import NetworkSolver, feature_refusal_id
from ..config_validate import validate_options
from ...constants import default_verbose
from ...api.io.logging import LineError
from line_solver.api.io.errors import LineUnsupportedError
from ...api.sn.getters import sn_get_arvr_from_tput
from ...api.sn.transforms import sn_get_residt_from_respt

# The RCAT family: every method this solver serves.
# SolverAG's row of the method registry (doc/line-methods.json)
from line_solver.solvers.method_registry import methods as _registry_methods
_AG_METHODS = tuple(_registry_methods('AG'))
# Rows of that registry dispatched only by the finite LAL Composition branch
# (python prototype); a Network is never offered them.
_LAL_ONLY_METHODS = ('ctmc', 'rcat', 'meanfield', 'grouped')
_NETWORK_METHODS = tuple(m for m in _AG_METHODS if m not in _LAL_ONLY_METHODS)
_LAL_METHODS = tuple(m for m in _AG_METHODS if m in ('default', 'inap', 'inaprc') + _LAL_ONLY_METHODS)

# Process types the RCAT phase construction can represent. An ALLOW-list on
# purpose: a type nobody has checked against this construction must be refused,
# not answered. Compared BY NAME, never by the raw enum value, because the
# numbering differs across codebases.
_RCAT_PROCESS_NAMES = frozenset((
    'EXP', 'ERLANG', 'HYPEREXP', 'PH', 'APH', 'COXIAN', 'COX2', 'MAP', 'MMPP2',
    'DET', 'UNIFORM', 'GAMMA', 'PARETO', 'WEIBULL', 'LOGLOGISTIC', 'MASSATORIGIN', 'LOGNORMAL', 'REPLAYER',
    'IMMEDIATE', 'DISABLED',
))


def _proc_name(procid) -> Optional[str]:
    """The process type's NAME, whatever representation sn.procid holds."""
    if procid is None:
        return None
    if hasattr(procid, 'name'):
        return procid.name
    try:
        if np.isnan(float(procid)):
            return None
    except (TypeError, ValueError):
        return str(procid)
    from ...constants import ProcessType
    try:
        return ProcessType(int(procid)).name
    except (ValueError, TypeError):
        return None


def _has_signal_class(sn) -> bool:
    """True when the model declares at least one G-network signal class."""
    issignal = getattr(sn, 'issignal', None)
    if issignal is None:
        return False
    issignal = np.asarray(issignal, dtype=float)
    return issignal.size > 0 and bool(np.any(issignal > 0))


@dataclass
class SolverAGOptions:
    """Options for SolverAG.

    Attributes:
        method: 'default', 'inap', 'inaprc', 'inapinf' or 'exact'
        tol: Convergence tolerance of the reversed-rate fixed point. 1e-4 and
            100 sweeps are the MATLAB defaults (SolverOptions('AG') sets
            iter_max, iter_tol falls through to the global 1e-4); the fixed
            point is only linearly convergent, so a looser tolerance stops it
            ~1e-4 short of the limit and the two codebases must agree on where.
        max_iter: Maximum sweeps
        config: Per-run knobs. 'maxStates' truncates an open agent's
            queue-length dimension (default 100; 'inapinf' ignores it). 'exec'
            selects the execution backend -- 'serial' (default), 'parallel' (alias 'para') or
            'cluster' -- with 'nworkers' sizing the thread pool, 'endpoints'
            listing the ag-worker addresses and 'worker_timeout' bounding the
            wait on one. See exec_backend for why every backend produces the
            same iterates.
        verbose: Print debug information
    """
    method: str = 'default'
    tol: float = 1e-4
    max_iter: int = 100
    groups: Optional[List[List[str]]] = None
    group_max_states: int = 256
    # Reachable-state limit of the exact CTMC a finite LAL Composition tries
    # first under method 'default'; beyond it 'default' falls back to an AG
    # decomposition. Method 'ctmc' honours it too.
    lal_ctmc_max_states: int = 1000
    config: Dict[str, Any] = field(default_factory=dict)
    verbose: bool = field(default_factory=default_verbose)
    timeout: float = float('inf')
    lang: str = field(default_factory=lambda: os.environ.get('LINE_SOLVER_LANG', 'python'))
    # Arithmetic backend, lang='cpp' ONLY: 'double' (default), 'exact' or
    # 'real:<digits>'. Meaningless for the other langs, which are IEEE double
    # throughout, so line-cli is invoked without --arith unless the caller sets
    # it. `-s ag` carries every backend the model-solve path has, the RCAT fixed
    # point being linear algebra over the agent generators.
    arith: Optional[str] = None


class SolverAG(AvgResultsMixin, NetworkSolver):
    """Native Python agent-based (RCAT) solver."""

    ALGORITHMS = {
        'inap': INAPAlgorithm,
        'inaprc': INAPRCAlgorithm,
        'inapinf': INAPInfAlgorithm,
    }

    def __init__(self, network, method: str = 'default',
                 options: Optional[SolverAGOptions] = None, **kwargs):
        from ...lal.builder import Composition
        self._lal_composition = isinstance(network, Composition)
        self._lal_signature = None
        self.network = network
        # The shared feature gate in NetworkSolver, and the solver console, both
        # read self.model, as the other native solvers do.
        self.model = network
        self.sn = None if self._lal_composition else self._get_network_struct(network)
        self._seed = kwargs.get('seed', None)

        if options is None:
            options = SolverAGOptions(method=method)
        elif method != 'default':
            options.method = method
        for key, value in kwargs.items():
            if hasattr(options, key):
                setattr(options, key, value)
        self.options = options
        validate_options(self.options, 'AG')
        self.result = None
        self.enableChecks = kwargs.get('enableChecks', True)

    def _get_network_struct(self, network):
        if hasattr(network, 'getStruct'):
            return network.getStruct()
        if hasattr(network, 'get_struct'):
            return network.get_struct()
        return network

    def reset(self):
        """Drop the cached result so the next getter re-solves."""
        self.result = None
        return self

    def getName(self) -> str:
        return 'SolverAG'

    @staticmethod
    def listValidMethods() -> List[str]:
        return list(_NETWORK_METHODS)

    @staticmethod
    def listLALMethods() -> List[str]:
        """Methods available for a finite LAL Composition."""
        return list(_LAL_METHODS)

    list_lal_methods = listLALMethods

    def resolveMethod(self, options=None):
        """The identity, as MATLAB SolverAG (which has no override): 'default'
        is gated as itself. The dispatch maps 'default' and the vestigial
        'exact' onto inap in runAnalyzer, where MATLAB does."""
        return getattr(options or self.options, 'method', 'default')

    @staticmethod
    def getFeatureSet() -> set:
        """The RCAT feature envelope.

        The G-network names live here because the RCAT builder is the only code
        in LINE that reads sn.issignal.
        """
        return {
            'Sink', 'Source',
            'Fork', 'Join', 'Forker', 'Joiner',
            'Delay', 'DelayStation', 'Queue',
            'APH', 'Coxian', 'Erlang', 'Exp', 'HyperExp', 'MAP', 'MMPP2',
            'Det', 'Gamma', 'Lognormal', 'Pareto', 'Uniform', 'Weibull', 'LogLogistic', 'MassAtOrigin',
            # class switching is read off sn.rt by the action builder,
            # including a switch INTO a removal signal (SUS-9)
            'ClassSwitch', 'StatelessClassSwitcher', 'InfiniteServer',
            'SharedServer', 'Buffer', 'Dispatcher',
            'Server', 'JobSink', 'RandomSource', 'ServiceTunnel',
            'SchedStrategy_INF', 'SchedStrategy_PS',
            'SchedStrategy_FCFS',
            'RoutingStrategy_PROB', 'RoutingStrategy_RAND',
            'ClosedClass',
            # a self-looping class is its own single-station component
            # (solver_ag reads sn.isslc). MultiServer and FiniteCapacity are
            # deliberately absent: supportsModelMethod words both refusals
            # (RCAT drives rho = lambda/mu, and there is no buffer).
            'SelfLoopingClass',
            'OpenClass',
            'OpenSignal', 'ClosedSignal',
            'SignalType_NEGATIVE', 'SignalType_CATASTROPHE',
            'SignalBatchRemoval',
        }

    def getMethodFeatureSet(self, method):
        """Every AG method is the same decomposition, so they share one envelope.

        The genuine restrictions -- process type, single server -- are structural
        and are applied in supportsModelMethod.
        """
        return SolverAG.getFeatureSet()

    def supportsModelMethod(self, method) -> Tuple[bool, Optional[str]]:
        """Structural gate for the RCAT decomposition."""
        if self._lal_composition:
            if method not in _LAL_METHODS:
                return False, ('Finite LAL compositions support %s; other RCAT methods are not implemented.'
                               % ', '.join(_LAL_METHODS))
            from ...api.io.errors import LineUnsupportedError
            from ...lal.core import validate_model
            snapshot = self.model._model()
            try:
                # Every AG LAL path needs finite agents; a support query answers
                # validate_model's refusal (e.g. an unbounded queue) instead of
                # raising it.
                validate_model(snapshot)
            except (ValueError, LineUnsupportedError) as exc:
                return False, str(exc)
            from ...lal.core import model_features
            features = model_features(snapshot)
            if features and method not in ('default', 'ctmc'):
                # the RCAT, mean-field and grouped paths read the timed finite
                # kernel; the exact CTMC path interprets every extension
                return False, (f'SolverAG method {method} supports timed hand-declared agents only; the '
                               f'composition uses {", ".join(sorted(features))} actions (use ctmc).')
            if features and method == 'default':
                return True, None
            if method in ('inap', 'inaprc', 'rcat'):
                from .lal_rcat import structural_support, certificate_support
                ok, reason = structural_support(snapshot, method)
                if ok and method == 'rcat':
                    return certificate_support(snapshot)
                return ok, reason
            if method == 'grouped':
                from .lal_grouped import group_partition
                try:
                    group_partition(snapshot, self.options.groups, self.options.group_max_states)
                except ValueError as exc:
                    return False, str(exc)
            return True, None
        sn = self.sn
        procid = getattr(sn, 'procid', None)
        if procid is None:
            return True, None

        procid = np.asarray(procid, dtype=object)
        rates = np.asarray(getattr(sn, 'rates', np.zeros(procid.shape)), dtype=float)
        issignal = np.asarray(getattr(sn, 'issignal', np.zeros(procid.shape[1])),
                              dtype=float).ravel()

        nodetype = getattr(sn, 'nodetype', None)
        station_to_node = getattr(sn, 'stationToNode', None)

        def is_source(ist):
            if nodetype is None or station_to_node is None:
                return False
            from ...constants import NodeType
            node = int(np.asarray(station_to_node).ravel()[ist])
            nt = np.asarray(nodetype).ravel()[node]
            # NodeType is one IntEnum since 2026-09-17. It used to be a plain
            # Enum here with CamelCase members and an IntEnum in sn, so this
            # compared 'SOURCE' against 'Source' and was always False.
            return int(nt) == int(NodeType.SOURCE)

        for ist in range(procid.shape[0]):
            for r in range(procid.shape[1]):
                rate = rates[ist, r] if ist < rates.shape[0] and r < rates.shape[1] else 0.0
                # Only a process that is actually in use can mis-answer.
                if not np.isfinite(rate) or rate <= 0:
                    continue
                signal = r < issignal.size and issignal[r] > 0
                # A signal is a trigger with no service, so its service entry is
                # never read; only its Source arrival rate is, and that one must
                # stay exponential because the removal is folded into the agent
                # as a scalar rate.
                if signal and not is_source(ist):
                    continue
                name = _proc_name(procid[ist, r])
                if signal:
                    if name is None or name == 'EXP':
                        continue
                    return False, (
                        'The %s method needs an exponential signal arrival process (a '
                        'removal signal is folded into the agent as a scalar rate), but '
                        'station %d class %d is %s. Use SolverMAM (method \'dec.source\') '
                        'for such models.' % (method, ist + 1, r + 1, name))
                if name is None or name in _RCAT_PROCESS_NAMES:
                    continue
                return False, (
                    'The %s method supports processes with a Markovian (D0,D1) '
                    'representation only (RCAT builds a phase dimension per agent out of '
                    'it), but station %d class %d is %s. Use SolverMAM (method '
                    '\'dec.source\') for such models.' % (method, ist + 1, r + 1, name))

        # RCAT models every station single-server; see _kb/06-solver-catalog.md
        nservers = np.asarray(getattr(sn, 'nservers', []), dtype=float).ravel()
        for ist in range(nservers.size):
            c = nservers[ist]
            if np.isfinite(c) and c > 1:
                return False, (
                    'The %s method supports single-server stations only (RCAT does not '
                    'model sn.nservers, so a multiserver station is driven at rho = '
                    'lambda/mu instead of lambda/(c*mu)), but station %d has %d servers. '
                    'Use SolverMAM (method \'dec.source\') for multiserver models.'
                    % (method, ist + 1, int(c)))

        # An infinite server is a single-server component too, served exactly
        # only when its closed chain is conditioned; see ag_inf_supports.
        from .algorithms.ag_inap import ag_inf_supports
        inf_ok, inf_why = ag_inf_supports(sn)
        if not inf_ok:
            return False, inf_why

        # A FINITE BUFFER IS NOT SOMETHING RCAT CAN CARRY, and it was being
        # answered rather than refused: nothing under solver_ag reads sn.cap or
        # sn.classcap, so a capped station was decomposed as an unbounded one and
        # the table reported the UNCONSTRAINED figures (a closed 2-job tandem with
        # cap 1 on the second queue returned the same numbers with and without the
        # cap, 1.09 jobs in a buffer of 1). Lowering the component's level bound
        # (ag_inap: nlev = njobs[r]+1) to the buffer would not fix it: the
        # top-level boundary is a self-loop, which LOSES the arrival, whereas a
        # closed job refused at a full buffer must BLOCK the upstream departure,
        # and that coupling is exactly the independence RCAT assumes.
        # see _kb/06-solver-catalog.md
        cap_ok, cap_why = NetworkSolver.checkBindingCapacity(self.model, 'SolverAG')
        if not cap_ok:
            return False, cap_why

        return True, None

    supports_model_method = supportsModelMethod

    @staticmethod
    def defaultOptions() -> SolverAGOptions:
        return SolverAGOptions()

    def runAnalyzer(self) -> 'SolverAG':
        """Run the reversed-rate fixed point and store the mean measures."""
        if self._lal_composition:
            from .lal_ctmc import solve_composition
            if getattr(self.options, 'lang', 'python') != 'python':
                raise LineUnsupportedError(
                    'SolverAG LAL compositions currently require lang="python".',
                    error_id='LINE:unsupported:Language')
            method = self.resolveMethod(self.options)
            ok, reason = self.supportsModelMethod(method)
            if not ok:
                raise LineUnsupportedError(reason, error_id='LINE:unsupported:Method')
            signature = (repr(self.model._model()), bool(getattr(self.model, 'source_truncated', False)), repr(self.options))
            fallback_reason = None
            if method in ('default', 'ctmc'):
                try:
                    result = solve_composition(self.model, max_states=self.options.lal_ctmc_max_states)
                except LineUnsupportedError as exc:
                    if method != 'default' or exc.identifier != 'LINE:unsupported:StateSpace':
                        raise
                    from ...lal.core import model_features
                    if model_features(self.model._model()):
                        raise   # no approximate method reads the extended actions
                    supported, _ = self.supportsModelMethod('inaprc')
                    fallback_reason = str(exc)
                    method = 'inaprc' if supported else 'meanfield'
            if method in ('inap', 'inaprc', 'rcat'):
                from .lal_rcat import solve_composition as solve_rcat, certify_result
                try:
                    result = solve_rcat(self.model, tol=self.options.tol,
                                        max_iter=self.options.max_iter, method='inaprc' if method == 'rcat' else method)
                except LineUnsupportedError as exc:
                    if fallback_reason is None:
                        raise
                    raise LineUnsupportedError(f'{fallback_reason} AG decomposition also refused the model: {exc}',
                                               error_id='LINE:unsupported:StateSpace') from exc
                if not result.converged:
                    import warnings
                    warnings.warn(f'SolverAG LAL {method} did not converge within the iteration limit.',
                                  RuntimeWarning)
                if method == 'rcat' or fallback_reason is not None:
                    certified, reason = certify_result(self.model, result, self.options.tol)
                    if method == 'rcat' and not certified:
                        raise LineUnsupportedError(f'RCAT product form could not be certified: {reason}',
                                                   error_id='LINE:unsupported:ProductForm')
                    if fallback_reason is not None and not certified:
                        result.diagnostics['certificate_reason'] = reason
            if method == 'meanfield':
                from .lal_meanfield import solve_composition as solve_meanfield
                try:
                    result = solve_meanfield(self.model, tol=self.options.tol, max_iter=self.options.max_iter)
                except LineUnsupportedError as exc:
                    if fallback_reason is None:
                        raise
                    raise LineUnsupportedError(f'{fallback_reason} Mean-field decomposition also refused the model: {exc}',
                                               error_id='LINE:unsupported:StateSpace') from exc
                if not result.converged:
                    import warnings
                    warnings.warn('SolverAG LAL meanfield did not converge within the iteration limit.', RuntimeWarning)
            if method == 'grouped':
                from .lal_grouped import solve_composition as solve_grouped
                result = solve_grouped(self.model, self.options.groups, max_states=self.options.group_max_states,
                                       tol=self.options.tol, max_iter=self.options.max_iter)
                if not result.converged:
                    import warnings
                    warnings.warn('SolverAG LAL grouped did not converge within the iteration limit.', RuntimeWarning)
            # A flattened LINE import with an explicit cutoff represents that
            # finite truncation, not the original unbounded network.
            result.truncated = bool(getattr(self.model, 'source_truncated', False))
            if result.truncated and getattr(result, 'exact', False):
                result.exact = False
                result.state_table.attrs['exact'] = False
                result.action_table.attrs['exact'] = False
            if method == 'ctmc' or (method == 'default' and fallback_reason is None):
                result.exact = not result.truncated
                result.state_table.attrs['exact'] = result.exact
                result.action_table.attrs['exact'] = result.exact
            result.fallback_reason = fallback_reason
            result.state_table.attrs['truncated'] = result.truncated
            result.action_table.attrs['truncated'] = result.truncated
            result.state_table.attrs['fallback_reason'] = fallback_reason
            result.action_table.attrs['fallback_reason'] = fallback_reason
            self.result = result
            self._lal_signature = signature
            return self
        if getattr(self.options, 'lang', 'python') == 'java':
            from ..jar_dispatch import populate_java_result
            populate_java_result(self)
            return self
        # see _kb/06-solver-catalog.md ("SolverAG under lang='cpp'"); an absent
        # binary is the only automatic fallback, a C++ refusal propagates.
        # `_CPP_SOLVER_TOKENS` carried 'AG' from the start, so the method name
        # resolved and the arm still could not be reached: without this branch
        # lang='cpp' ran the NATIVE solver and reported it as C++.
        if getattr(self.options, 'lang', 'python') == 'cpp':
            from ..cpp_dispatch import LineCliNotAvailable, populate_cpp_result
            try:
                populate_cpp_result(self)
                return self
            except LineCliNotAvailable as e:
                import warnings
                warnings.warn("SolverAG: lang='cpp' requested but the C++ solver is "
                              "unavailable (%s); falling back to lang='python'." % e)

        method = self.resolveMethod(self.options)

        if getattr(self, 'enableChecks', True):
            ok, reason = self.supportsModelMethod(method)
            if not ok:
                raise LineUnsupportedError(
                    'This model contains features not supported by the solver. ' + reason,
                    error_id=feature_refusal_id(reason))

        start_time = time.time()

        # 'default' and 'exact' run as inap (MATLAB runAnalyzer); the gate above asked the requested name.
        if method in ('default', 'exact'):
            method = 'inap'
        algo_class = self.ALGORITHMS.get(method)
        if algo_class is None:
            raise ValueError(
                "Unknown AG method '%s'. Valid methods: %s"
                % (method, ', '.join(_NETWORK_METHODS)))

        self.result = algo_class().solve(self.sn, self.options)

        # 'default' resolves to inap and 'exact' falls back to it with a warning
        # (AutoCAT is unreachable). Report what actually ran: 'exact' is
        # classified globally as an exact method, so leaving the name in place
        # would banner an iterative approximation as exact.
        self.result.method = method

        # A Source station's throughput is its arrival rate, not a solved value.
        if self.result.TN is not None and hasattr(self.sn, 'sched'):
            rates = getattr(self.sn, 'rates', None)
            if rates is not None:
                rates = np.asarray(rates, dtype=float)
                for ist in range(min(self.result.TN.shape[0], rates.shape[0])):
                    sched = self.sn.sched.get(ist, None) if hasattr(self.sn.sched, 'get') else None
                    name = getattr(sched, 'name', None)
                    if name == 'EXT':
                        self.result.TN[ist, :] = rates[ist, :]

        # THE ARRIVAL RATE IS A ROUTING TRANSFORM OF THE THROUGHPUTS, not a copy of
        # them. Leaving it unset made the table fall back to AN = TN, which is only
        # right when flow balances -- and an RCAT fixed point does NOT balance flow
        # on a closed network (INAP is stated for open ones), so the column read as
        # the station's own throughput while MATLAB and the JAR, which both apply
        # this transform, reported the upstream one. On the closed 2-queue cycle
        # that is 0.623 against MATLAB's 0.570 in the same cell.
        if self.result.TN is not None:
            self.result.AN = sn_get_arvr_from_tput(self.sn, self.result.TN)

        if self.result.RN is not None:
            self.result.WN = sn_get_residt_from_respt(self.sn, self.result.RN, None)

        self.result.runtime = time.time() - start_time
        return self

    def _ensureAvgResults(self):
        if (self.result is None or
                (self._lal_composition and self._lal_signature !=
                 (repr(self.model._model()), bool(getattr(self.model, 'source_truncated', False)), repr(self.options)))):
            self.runAnalyzer()

    def getAvgTable(self):
        """Return state probabilities for LAL, or the network average table."""
        if not self._lal_composition:
            return super().getAvgTable()
        self._ensureAvgResults()
        return self.result.state_table.copy()

    def getActTable(self):
        """Return steady-state labelled event rates for a finite LAL composition."""
        if not self._lal_composition:
            raise LineUnsupportedError('getActTable requires a finite LAL composition.',
                                       error_id='LINE:unsupported:Model')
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

    def getAvg(self):
        if self._lal_composition:
            raise LineUnsupportedError(
                'Queueing-network averages are not defined for a general LAL composition; '
                'use getAvgTable() for state probabilities or getActTable() for event rates.',
                error_id='LINE:unsupported:Metric')
        return super().getAvg()

    def getAGResult(self):
        """Return the network or LAL result container, solving first if needed."""
        self._ensureAvgResults()
        return self.result

    def getAGDiagnostics(self, *, compare_ctmc=False, max_states=None):
        """Return diagnostics and optionally compare against a finite CTMC.

        ``max_states=None`` bounds the comparison CTMC only by the dense
        storage limit of the LAL CTMC path, as SolverCTMC does.
        """
        if not self._lal_composition:
            raise LineUnsupportedError('getAGDiagnostics currently requires a LAL composition.',
                                       error_id='LINE:unsupported:Model')
        self._ensureAvgResults()
        diagnostics = dict(getattr(self.result, 'diagnostics', {'product_form_certified': False,
                                    'certificate_reason': 'The selected method is finite CTMC analysis.'}))
        if compare_ctmc:
            if self.result.method not in ('inap', 'inaprc', 'rcat', 'meanfield', 'grouped'):
                raise LineUnsupportedError('CTMC comparison requires an AG decomposition result.',
                                           error_id='LINE:unsupported:Method')
            from .lal_rcat import compare_with_ctmc
            diagnostics['ctmc_comparison'] = compare_with_ctmc(self.model, self.result, max_states=max_states)
        return diagnostics


__all__ = ['SolverAG', 'SolverAGOptions', 'AGResult']

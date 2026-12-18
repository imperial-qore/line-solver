"""
FLD Solver analyzers.

Native Python implementation of FLD solver analyzers that orchestrate
method selection and provide the main entry point for fluid analysis.

Port from:



"""

import numpy as np
from dataclasses import dataclass, field
from typing import Optional, List, Dict, Any, Tuple
import time

from ...sn import (
    NetworkStruct,
    SchedStrategy,
    NodeType,
)
from ...sn.getters import sn_get_arvr_from_tput
from ...sn.transforms import sn_get_residt_from_respt
# Import standalone FluFluQueue using direct file import to avoid butools package dependency
# This is necessary because the queues __init__.py imports modules that require external butools
import importlib.util as _imputil
import os as _os
_fluflu_path = _os.path.join(_os.path.dirname(__file__), '..', '..', '..', 'lib', 'thirdparty', 'butools', 'queues', 'flufluqueue.py')
_fluflu_spec = _imputil.spec_from_file_location('flufluqueue', _fluflu_path)
_fluflu_module = _imputil.module_from_spec(_fluflu_spec)
_fluflu_spec.loader.exec_module(_fluflu_module)
FluFluQueue = _fluflu_module.FluFluQueue
FluFluResultData = _fluflu_module.FluFluResult
from .handler import solver_fld, SolverFLDOptions, SolverFLDReturn
from line_solver.api.io.errors import LineInputError, LineUnsupportedError


def _sched_is(station_sched, *strategies) -> bool:
    """
    Check if station_sched matches any of the given strategies.

    Handles both enum and integer representations of scheduling strategies.

    Args:
        station_sched: Scheduling strategy (enum or int)
        strategies: SchedStrategy enum values to check against

    Returns:
        True if station_sched matches any of the strategies
    """
    if station_sched is None:
        return False
    for strat in strategies:
        if station_sched == strat:
            return True
        if hasattr(station_sched, 'value') and station_sched.value == strat.value:
            return True
        if isinstance(station_sched, int) and station_sched == strat.value:
            return True
    return False


@dataclass
class FLDResult:
    """
    Result of FLD solver analysis.

    Attributes:
        QN: Mean queue lengths (M x K)
        UN: Utilizations (M x K)
        RN: Response times (M x K)
        TN: Throughputs (M x K)
        CN: Cycle times (1 x K)
        XN: System throughputs (1 x K)
        AN: Arrival rates (M x K)
        WN: Waiting times (M x K)
        QNt: Transient queue lengths
        UNt: Transient utilizations
        TNt: Transient throughputs
        t: Time vector
        odeStateVec: Final ODE state vector
        iter: Number of iterations
        runtime: Runtime in seconds
        method: Method used
    """
    QN: Optional[np.ndarray] = None
    UN: Optional[np.ndarray] = None
    RN: Optional[np.ndarray] = None
    TN: Optional[np.ndarray] = None
    CN: Optional[np.ndarray] = None
    XN: Optional[np.ndarray] = None
    AN: Optional[np.ndarray] = None
    WN: Optional[np.ndarray] = None
    QNt: Optional[List] = None
    UNt: Optional[List] = None
    TNt: Optional[List] = None
    t: Optional[np.ndarray] = None
    odeStateVec: Optional[np.ndarray] = None
    iter: int = 0
    runtime: float = 0.0
    method: str = ""


def matrix_method_analyzer(
    sn: NetworkStruct,
    options: Optional[SolverFLDOptions] = None
) -> SolverFLDReturn:
    """
    Matrix method analyzer for fluid analysis.

    Implements the matrix-based fluid analysis as per Ruuskanen et al., PEVA 151 (2021).
    Uses ODE integration with the transition rate matrix W to compute transient and
    steady-state performance metrics.

    Args:
        sn: Network structure
        options: Solver options

    Returns:
        SolverFLDReturn with performance metrics
    """
    if options is None:
        options = SolverFLDOptions(method='matrix')
    else:
        options.method = 'matrix'

    return solver_fld(sn, options)


def closing_method_analyzer(
    sn: NetworkStruct,
    options: Optional[SolverFLDOptions] = None
) -> SolverFLDReturn:
    """
    Closing method analyzer for fluid analysis.

    Uses closing approximations and state-dependent methods for networks
    that cannot be handled by the matrix method (e.g., DPS, open classes).

    Integrates the fluid ODEs of solver_fluid_closing.m (INF/EXT/PS/DPS/FCFS/
    GPS drift, FCFS closing iteration) through ClosingMethod, the same port
    SolverFLD runs for method 'closing'.

    Args:
        sn: Network structure
        options: Solver options

    Returns:
        SolverFLDReturn with performance metrics

    References:
        MATLAB: matlab/src/solvers/FLD/solver_fluid_closing.m
    """
    # The port of solver_fluid_closing.m lives in
    # solvers/solver_fld/methods/closing.py (ClosingMethod), which SolverFLD
    # itself runs for method 'closing'. This entry point delegates to it, so the
    # api-level analyzer and the solver return the same answer.
    from ....solvers.solver_fld.options import SolverFLDOptions as _ClosingOptions
    from ....solvers.solver_fld.methods.closing import ClosingMethod

    start_time = time.time()

    if options is None:
        options = SolverFLDOptions(method='closing')
    else:
        options.method = 'closing'

    copts = _ClosingOptions(method='closing')
    copts.tol = options.tol
    copts.verbose = options.verbose
    copts.stiff = options.stiff
    copts.iter_max = options.iter_max
    copts.timespan = options.timespan
    copts.init_sol = options.init_sol
    copts.odemaxstep = options.odemaxstep
    copts.odesolver = options.odesolver
    copts.hide_immediate = options.hide_immediate
    copts.config = dict(options.config) if options.config else {}
    if options.tranpoints is not None:
        copts.tranpoints = options.tranpoints

    res = ClosingMethod(sn, copts).solve()

    M = sn.nstations
    K = sn.nclasses
    t = np.asarray(res.t, dtype=float).ravel() if res.t is not None else np.array([0.0])
    nt = len(t)

    def _per_time(series):
        # SolverFLDReturn carries one (M x K) array per time point; ClosingMethod
        # keys its trajectories by (station, class).
        out = [np.zeros((M, K)) for _ in range(nt)]
        for (i, k), traj in (series or {}).items():
            traj = np.asarray(traj, dtype=float).ravel()
            for j in range(min(nt, len(traj))):
                out[j][i, k] = traj[j]
        return out

    return SolverFLDReturn(
        Q=res.QN,
        U=res.UN,
        R=res.RN,
        T=res.TN,
        C=res.CN,
        X=res.XN,
        Qt=_per_time(res.QNt),
        Ut=_per_time(res.UNt),
        Tt=_per_time(res.TNt),
        t=t,
        odeStateVec=res.xvec,
        runtime=time.time() - start_time,
        method='closing',
        it=res.iterations,
    )


def _has_dps_scheduling(sn: NetworkStruct) -> bool:
    """
    Check if network has DPS (Discriminatory Processor Sharing) scheduling.

    Args:
        sn: Network structure

    Returns:
        True if any station has DPS scheduling
    """
    sched_dict = sn.sched if sn.sched else {}
    for i in range(sn.nstations):
        station_sched = sched_dict.get(i)
        if station_sched is None:
            continue
        # Handle both enum and integer representations
        if station_sched == SchedStrategy.DPS:
            return True
        if hasattr(station_sched, 'value') and station_sched.value == SchedStrategy.DPS.value:
            return True
        if isinstance(station_sched, int) and station_sched == SchedStrategy.DPS.value:
            return True
    return False


def _has_open_classes(sn: NetworkStruct) -> bool:
    """
    Check if network has open classes (sources).

    Args:
        sn: Network structure

    Returns:
        True if any node is a Source
    """
    for i in range(len(sn.nodetype)):
        if sn.nodetype[i] == NodeType.SOURCE:
            return True
    return False


def solver_fld_analyzer(
    sn: NetworkStruct,
    options: Optional[SolverFLDOptions] = None
) -> FLDResult:
    """
    FLD Analyzer - main entry point for fluid analysis.

    Selects appropriate fluid method based on network characteristics
    and solver options, then performs the analysis.

    Supported methods:
        - 'matrix': Matrix-based fluid analysis (Ruuskanen et al.)
        - 'closing': Closing approximation for state-dependent networks
        - 'statedep': State-dependent fluid analysis
        - 'mfq': Markovian Fluid Queue for single-queue open systems
        - 'default': Automatic method selection

    Args:
        sn: Network structure
        options: Solver options (method, tolerance, verbosity)

    Returns:
        FLDResult with all performance metrics

    Raises:
        RuntimeError: For unsupported configurations
    """
    start_time = time.time()

    if options is None:
        options = SolverFLDOptions()

    method = options.method.lower()

    result = FLDResult()
    ret = None

    # Handle MFQ method separately (returns FLDResult directly)
    if method == 'mfq':
        return mfq_analyzer(sn, options)

    # Determine actual method
    if method == 'default':
        has_open = _has_open_classes(sn)
        has_dps = _has_dps_scheduling(sn)

        if has_open or has_dps:
            # Use closing method for open classes or DPS
            method = 'closing'
            ret = closing_method_analyzer(sn, options)
        else:
            # Use matrix method for closed networks
            method = 'matrix'
            ret = matrix_method_analyzer(sn, options)

    elif method == 'matrix':
        if _has_dps_scheduling(sn):
            if options.verbose:
                print("Warning: Matrix method does not support DPS scheduling. Using closing method.")
            method = 'closing'
            ret = closing_method_analyzer(sn, options)
        else:
            ret = matrix_method_analyzer(sn, options)

    elif method in ['closing', 'statedep']:
        ret = closing_method_analyzer(sn, options)

    else:
        # Unsupported method - try matrix as fallback
        if options.verbose:
            print(f"Warning: Unsupported FLD method '{method}'. Using matrix method.")
        method = 'matrix'
        ret = matrix_method_analyzer(sn, options)

    # Copy results from handler return
    if ret is not None:
        result.QN = ret.Q
        result.UN = ret.U
        result.RN = ret.R
        result.TN = ret.T
        result.CN = ret.C
        result.XN = ret.X
        result.AN = sn_get_arvr_from_tput(sn, ret.T) if ret.T is not None else None  # Compute proper arrival rates
        result.WN = sn_get_residt_from_respt(sn, ret.R, None) if ret.R is not None else None  # Compute proper residence times
        result.QNt = ret.Qt
        result.UNt = ret.Ut
        result.TNt = ret.Tt
        result.t = ret.t
        result.odeStateVec = ret.odeStateVec
        result.iter = ret.it

    result.runtime = time.time() - start_time
    result.method = method

    return result


def mfq_analyzer(
    sn: NetworkStruct,
    options: Optional[SolverFLDOptions] = None
) -> FLDResult:
    """
    MFQ (Markovian Fluid Queue) analyzer for single-queue open systems.

    Uses BUTools FluFluQueue function to compute exact steady-state queue length
    and sojourn time moments for single-queue networks with phase-type arrivals
    and service distributions.

    Applicability:
    - Single-queue open system: Source -> Queue -> Sink
    - Single-server (c=1) or infinite-server (c=Inf)
    - Exponential or phase-type distributions

    Args:
        sn: Network structure
        options: Solver options

    Returns:
        FLDResult with performance metrics

    Raises:
        RuntimeError: If topology is not suitable for MFQ
    """
    start_time = time.time()

    if options is None:
        options = SolverFLDOptions(method='mfq')

    M = sn.nstations
    K = sn.nclasses

    result = FLDResult()
    result.QN = np.zeros((M, K))
    result.UN = np.zeros((M, K))
    result.RN = np.zeros((M, K))
    result.TN = np.zeros((M, K))
    result.WN = np.zeros((M, K))
    result.AN = np.zeros((M, K))

    # Validate topology
    topology_info = _validate_mfq_topology(sn)
    if not topology_info['is_valid']:
        raise LineUnsupportedError(f"MFQ requires single-queue topology: {topology_info['error_msg']}", error_id='LINE:unsupported:Structure')

    source_station = topology_info['source_station']
    queue_station = topology_info['queue_station']

    # Process each open class
    for k in range(K):
        njobs_k = sn.njobs[0, k] if hasattr(sn.njobs, 'shape') else sn.njobs[k]
        if njobs_k == float('inf') or njobs_k == np.inf:
            # Open class
            class_result = _analyze_open_class_mfq(sn, k, source_station, queue_station, options)

            result.QN[queue_station, k] = class_result['mean_queue_length']
            result.RN[queue_station, k] = class_result['mean_response_time']
            result.TN[queue_station, k] = class_result['throughput']
            result.UN[queue_station, k] = class_result['utilization']

            # Throughput at source equals queue throughput
            result.TN[source_station, k] = class_result['throughput']

    # Create dummy state vector for compatibility
    result.odeStateVec = np.zeros((1, 1))
    result.runtime = time.time() - start_time
    result.method = 'mfq'

    return result


def _validate_mfq_topology(sn: NetworkStruct) -> dict:
    """
    Validates that the network has a single-queue topology suitable for MFQ.
    """
    info = {
        'is_valid': False,
        'error_msg': '',
        'source_node': -1,
        'queue_node': -1,
        'sink_node': -1,
        'source_station': -1,
        'queue_station': -1
    }

    # Check for open classes
    has_open_class = False
    for k in range(sn.nclasses):
        njobs_k = sn.njobs[0, k] if hasattr(sn.njobs, 'shape') else sn.njobs[k]
        if njobs_k == float('inf') or njobs_k == np.inf:
            has_open_class = True
            break

    if not has_open_class:
        info['error_msg'] = "Not an open model - all classes are closed"
        return info

    # Find Source, Queue, and Sink nodes
    source_node = -1
    queue_node = -1
    sink_node = -1
    source_count = 0
    queue_count = 0
    sink_count = 0

    for i in range(sn.nnodes):
        node_type = sn.nodetype[i]
        if node_type == NodeType.SOURCE:
            source_node = i
            source_count += 1
        elif node_type == NodeType.QUEUE:
            queue_node = i
            queue_count += 1
        elif node_type == NodeType.SINK:
            sink_node = i
            sink_count += 1

    # Validate counts
    if source_count == 0:
        info['error_msg'] = "No source node found"
        return info
    if source_count > 1:
        info['error_msg'] = f"Multiple source nodes found ({source_count})"
        return info
    if sink_count == 0:
        info['error_msg'] = "No sink node found"
        return info
    if sink_count > 1:
        info['error_msg'] = f"Multiple sink nodes found ({sink_count})"
        return info
    if queue_count == 0:
        info['error_msg'] = "No queue node found"
        return info
    if queue_count > 1:
        info['error_msg'] = f"Multiple queue nodes found ({queue_count}) - MFQ supports single queue only"
        return info

    # Get station indices
    source_station = int(sn.nodeToStation[source_node])
    queue_station = int(sn.nodeToStation[queue_node])

    # Check server count (single-server or infinite-server)
    c = sn.nservers[queue_station, 0] if hasattr(sn.nservers, 'shape') else sn.nservers[queue_station]
    if c > 1 and c < float('inf'):
        info['error_msg'] = f"Multi-server queue (c={c}) not supported - MFQ requires c=1 or c=Inf"
        return info

    info['is_valid'] = True
    info['source_node'] = source_node
    info['queue_node'] = queue_node
    info['sink_node'] = sink_node
    info['source_station'] = source_station
    info['queue_station'] = queue_station
    return info


def _analyze_open_class_mfq(
    sn: NetworkStruct,
    class_idx: int,
    source_station: int,
    queue_station: int,
    options: SolverFLDOptions
) -> dict:
    """
    Analyzes an open class using FluFluQueue.
    """
    # Extract arrival rate
    lambda_rate = sn.rates[source_station, class_idx]
    if np.isnan(lambda_rate) or lambda_rate <= 0:
        raise LineInputError(f"No valid arrival rate for class {class_idx} at source", error_id='LINE:input:Model')

    # Extract service rate (mean)
    mu_rate = sn.rates[queue_station, class_idx]
    if np.isnan(mu_rate) or mu_rate <= 0:
        raise LineInputError(f"No valid service rate for class {class_idx} at queue", error_id='LINE:input:Model')

    # Check stability
    rho = lambda_rate / mu_rate
    if rho >= 1.0:
        # Unstable system
        return {
            'mean_queue_length': float('inf'),
            'mean_response_time': float('inf'),
            'throughput': lambda_rate,
            'utilization': 1.0
        }

    # Extract process matrices
    arrival_params = _extract_arrival_process(sn, source_station, class_idx, lambda_rate)
    service_params = _extract_service_process(sn, queue_station, class_idx, mu_rate)

    # Check if simple M/M/1 case
    is_simple_exponential = arrival_params['is_simple'] and service_params['is_simple']

    if is_simple_exponential:
        # Use analytical M/M/1 formulas
        mean_L = rho / (1 - rho)
        mean_W = 1.0 / (mu_rate - lambda_rate)
        fl_moms = [mean_L]
        st_moms = [mean_W]
    else:
        # Use FluFluQueue for general case
        prec = max(options.tol, 1e-14)
        srv0stop = True  # Work-conserving behavior

        flu_result = FluFluQueue(
            Qin=arrival_params['Q'],
            Rin=arrival_params['R'],
            Qout=service_params['Q'],
            Rout=service_params['R'],
            srv0stop=srv0stop,
            numFluidMoments=2,
            numSojournMoments=2,
            prec=prec
        )

        if flu_result.fluidMoments is None:
            raise RuntimeError("FluFluQueue did not return fluid moments")
        if flu_result.sojournMoments is None:
            raise RuntimeError("FluFluQueue did not return sojourn moments")

        fl_moms = flu_result.fluidMoments
        st_moms = flu_result.sojournMoments

    # Map moments to LINE metrics
    mean_queue_length = fl_moms[0]
    mean_response_time = st_moms[0]

    # Throughput from Little's Law: X = L / W
    FINE_TOL = 1e-10
    if mean_response_time > FINE_TOL:
        throughput = mean_queue_length / mean_response_time
    else:
        throughput = lambda_rate

    # Utilization: U = lambda * E[S]
    utilization = min(1.0, lambda_rate / mu_rate)

    return {
        'mean_queue_length': mean_queue_length,
        'mean_response_time': mean_response_time,
        'throughput': throughput,
        'utilization': utilization
    }


def _extract_arrival_process(
    sn: NetworkStruct,
    station_idx: int,
    class_idx: int,
    lambda_rate: float
) -> dict:
    """
    Extracts arrival process parameters (Q, R matrices) from network structure.
    """
    # Check if proc data is available
    station = sn.stations[station_idx] if hasattr(sn, 'stations') else station_idx
    jobclass = sn.jobclasses[class_idx] if hasattr(sn, 'jobclasses') else class_idx

    proc = None
    if hasattr(sn, 'proc') and sn.proc is not None:
        if station in sn.proc and jobclass in sn.proc[station]:
            proc = sn.proc[station][jobclass]

    if proc is None or len(proc) == 0:
        # Simple Poisson arrival (1-state)
        return {
            'Q': np.zeros((1, 1)),
            'R': np.array([[lambda_rate]]),
            'is_simple': True
        }

    # Check number of phases
    n_phases = proc[0].shape[0]
    if n_phases == 1:
        # Single state: Poisson arrival
        return {
            'Q': np.zeros((1, 1)),
            'R': np.array([[lambda_rate]]),
            'is_simple': True
        }

    # Multi-phase: Extract D0, D1 and convert to (Q, R) format
    # D0 + D1 = Q (generator), sum of D1 row = R (fluid rate)
    D0 = np.asarray(proc[0])
    D1 = np.asarray(proc[1])

    Q = D0 + D1
    R = np.zeros((n_phases, n_phases))
    for i in range(n_phases):
        R[i, i] = np.sum(D1[i, :])

    return {'Q': Q, 'R': R, 'is_simple': False}


def _extract_service_process(
    sn: NetworkStruct,
    station_idx: int,
    class_idx: int,
    mu_rate: float
) -> dict:
    """
    Extracts service process parameters (Q, R matrices) from network structure.
    """
    # Check if proc data is available
    station = sn.stations[station_idx] if hasattr(sn, 'stations') else station_idx
    jobclass = sn.jobclasses[class_idx] if hasattr(sn, 'jobclasses') else class_idx

    proc = None
    if hasattr(sn, 'proc') and sn.proc is not None:
        if station in sn.proc and jobclass in sn.proc[station]:
            proc = sn.proc[station][jobclass]

    if proc is None or len(proc) == 0:
        # Simple exponential service (1-phase)
        return {
            'Q': np.zeros((1, 1)),
            'R': np.array([[mu_rate]]),
            'is_simple': True
        }

    # Check number of phases
    n_phases = proc[0].shape[0]
    if n_phases == 1:
        # Single phase: exponential service
        return {
            'Q': np.zeros((1, 1)),
            'R': np.array([[mu_rate]]),
            'is_simple': True
        }

    # Multi-phase: Extract D0, D1 and convert to (Q, R) format
    D0 = np.asarray(proc[0])
    D1 = np.asarray(proc[1])

    Q = D0 + D1
    R = np.zeros((n_phases, n_phases))
    for i in range(n_phases):
        R[i, i] = np.sum(D1[i, :])

    return {'Q': Q, 'R': R, 'is_simple': False}


__all__ = [
    'FLDResult',
    'solver_fld_analyzer',
    'matrix_method_analyzer',
    'closing_method_analyzer',
    'mfq_analyzer',
]

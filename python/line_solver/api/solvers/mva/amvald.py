"""
Approximate MVA for Load-Dependent (AMVA-LD) networks.

This module implements the approximate MVA solver for load-dependent
queueing networks using QD-AMVA style corrections with under-relaxation.

References:
    Original MATLAB: matlab/src/solvers/MVA/solver_amvald.m
    Original MATLAB: matlab/src/solvers/MVA/solver_amvald_forward.m
"""

import functools
import math
import numpy as np
from line_solver.api.io import console as _console
from dataclasses import dataclass
from typing import Optional, Tuple, Dict
from enum import IntEnum

# Import the proper pfqn_lldfun and pfqn_cdfun from utils
from ...pfqn.utils import pfqn_lldfun, pfqn_cdfun, pfqn_jdfun
# Import SchedStrategy from the canonical source
from ....lang.base import SchedStrategy
from line_solver.api.io.errors import LineUnsupportedError, LineUnsupportedValueError
from line_solver import _timeutil

SCHED_INF, SCHED_FCFS, SCHED_SIRO, SCHED_PS, SCHED_HOL, SCHED_LCFSPR, SCHED_EXT = 0, 1, 2, 3, 4, 5, 6


def _divergence_is_expected(fn):
    """
    Run `fn` with IEEE-754 overflow/invalid reporting muted.

    On an unstable open station (offered load rho >= 1) the AMVA fixed point
    does not exist and the iteration below diverges by construction: queue
    lengths grow until they overflow to +Inf, after which Inf - Inf yields NaN
    in the convergence test. This is the intended sample path -- MATLAB's
    solver_amvald.m iterates identically and the saturated station is reported
    downstream as Util = 1, QLen = RespT = Inf by the caller's unstable-open
    capping. Only the numpy floating-point *flags* are muted here; every value
    produced is bit-identical to an unmuted run, so no divergence is hidden
    from the results.
    """
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        with np.errstate(over='ignore', invalid='ignore'):
            return fn(*args, **kwargs)
    return wrapper


def _normalize_sched_strategy(sched_value):
    """
    Normalize a SchedStrategy value to the local SchedStrategy enum.

    This handles the case where sched_value comes from a different SchedStrategy
    enum class instance (e.g., from a different module import path).
    """
    # Get the integer value regardless of which SchedStrategy class it's from
    if hasattr(sched_value, 'value'):
        val = sched_value.value
    elif isinstance(sched_value, int):
        val = sched_value
    else:
        val = SchedStrategy.FCFS.value

    # Map to the local SchedStrategy enum
    for member in SchedStrategy:
        if member.value == val:
            return member
    return SchedStrategy.FCFS


def _sched_to_int(sched_strategy) -> int:
    """Convert SchedStrategy to integer for JIT functions."""
    # Normalize first to handle different enum class instances
    sched_strategy = _normalize_sched_strategy(sched_strategy)

    if sched_strategy == SchedStrategy.INF:
        return SCHED_INF
    elif sched_strategy == SchedStrategy.FCFS:
        return SCHED_FCFS
    elif sched_strategy == SchedStrategy.SIRO:
        return SCHED_SIRO
    elif sched_strategy == SchedStrategy.PS:
        return SCHED_PS
    elif sched_strategy == SchedStrategy.HOL:
        return SCHED_HOL
    elif sched_strategy == SchedStrategy.LCFSPR:
        return SCHED_LCFSPR
    elif sched_strategy == SchedStrategy.EXT:
        return SCHED_EXT
    else:
        return SCHED_FCFS  # Default


def _build_sched_array(sched: Dict[int, int], M: int) -> np.ndarray:
    """Convert sched dict to numpy array for JIT functions."""
    sched_arr = np.zeros(M, dtype=np.int64)
    for k in range(M):
        sched_k = sched.get(k, SchedStrategy.FCFS)
        sched_arr[k] = _sched_to_int(sched_k)
    return sched_arr


@dataclass
class AmvaldOptions:
    """Options for AMVA-LD solver."""
    method: str = 'default'
    iter_tol: float = 1e-4  # Convergence tolerance (matches MATLAB lineDefaults iter_tol=1e-4)
    iter_max: int = 100     # Match MATLAB lineDefaults iter_max=100
    tol: float = 1e-4       # Tolerance for all other uses (matches MATLAB default tol=1e-4)
    verbose: bool = False
    init_sol: Optional[np.ndarray] = None  # Warm-start Qchain (M x K); ignored if shape is stale

    @dataclass
    class Config:
        multiserver: str = 'default'
        # np_priority: 'default'/'cl' is Chandy-Lakshmi [ChaL83] in the
        # arrival-instant utilization form of Eager-Lipscomb [EagL88]; 'shadow' is Sevcik
        # [Sev77]. [ChaL83] derives it for PREEMPTIVE priority; it is applied here at
        # non-preemptive (HOL) stations.
        np_priority: str = 'default'
        highvar: str = 'default'
        # Interlock matrix of Franks (1999), Eq. (4.7), already aggregated to the CHAIN
        # basis by solver_amva. None for every model but the layers of SolverLN.
        interlock_chain: object = None

    config: Config = None

    def __post_init__(self):
        if self.config is None:
            self.config = AmvaldOptions.Config()


def solver_amvald_cd_peak_post(sn, U, T):
    """Post-pass on the deaggregated per-class results of AMVA-LD.

    Stations with limited class dependence report utilization as T*S/peak,
    where peak is the user-declared per-class peak rate scaling
    (sn.cdscalingpeak, from set_class_dependence(beta, peak_rate_per_class)),
    matching the T*S/c convention of ordinary multiserver stations.

    Mirrors the post-pass of MATLAB solver_amvald.m (applied after
    sn_deaggregate_chain_results). U is modified in place and returned.

    Args:
        sn: NetworkStruct
        U: Per-class utilizations (nstations x nclasses), modified in place
        T: Per-class throughputs (nstations x nclasses)
    """
    cd = getattr(sn, 'cdscaling', None)
    if cd is None or len(cd) == 0:
        return U
    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    if np.any(np.isinf(njobs)):
        return U
    peak = sn.cdscalingpeak
    M = sn.nstations
    Kcls = sn.nclasses  # U and rates are class-indexed
    for ist in range(M):
        beta = (cd.get(ist) if isinstance(cd, dict)
                else (cd[ist] if ist < len(cd) else None))
        if beta is None or not callable(beta):
            continue
        for k in range(Kcls):
            bmax = peak[ist, k]
            rate = sn.rates[ist, k]
            if np.isfinite(rate) and rate > 0 and bmax > 0:
                U[ist, k] = T[ist, k] / rate / bmax
            else:
                U[ist, k] = 0.0
    return U


def solver_amvald_jd_peak_post(sn, U, T):
    """Joint-dependence twin of solver_amvald_cd_peak_post.

    Stations with limited joint dependence report utilization as T*S/peak,
    using the declared per-class peak rate scaling sn.jdscalingpeak. U is
    modified in place and returned.
    """
    jd = getattr(sn, 'jdscaling', None)
    if jd is None or len(jd) == 0:
        return U
    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    if np.any(np.isinf(njobs)):
        return U
    peak = sn.jdscalingpeak
    M = sn.nstations
    Kcls = sn.nclasses
    for ist in range(M):
        eta = (jd.get(ist) if isinstance(jd, dict)
               else (jd[ist] if ist < len(jd) else None))
        if eta is None or not callable(eta):
            continue
        for k in range(Kcls):
            bmax = peak[ist, k]
            rate = sn.rates[ist, k]
            if np.isfinite(rate) and rate > 0 and bmax > 0:
                U[ist, k] = T[ist, k] / rate / bmax
            else:
                U[ist, k] = 0.0
    return U


@dataclass
class AmvaldResult:
    """Result from AMVA-LD solver."""
    Q: np.ndarray      # Queue lengths (M x K)
    U: np.ndarray      # Utilization (M x K)
    R: np.ndarray      # Response times (M x K)
    T: np.ndarray      # Throughputs (M x K)
    C: np.ndarray      # Cycle times (1 x K)
    X: np.ndarray      # System throughputs (1 x K)
    lG: float          # Log normalizing constant
    totiter: int       # Total iterations
    # see _kb/06-solver-catalog.md (MVA: "AMVA convergence flag vs iteration count")
    converged: bool = True




def _build_amvald_static_ctx(M, K, nservers, lldscaling, cdscaling, jdscaling, sched, classprio, options):
    """Precompute loop-invariant station/option flags for _solver_amvald_forward_core."""
    sched_eff = [SchedStrategy.INF if math.isinf(float(nservers[k])) else sched.get(k, SchedStrategy.FCFS)
                 for k in range(M)]
    has_hol = any(s == SchedStrategy.HOL for s in sched_eff) or any(
        sched.get(k, SchedStrategy.FCFS) == SchedStrategy.HOL for k in range(M)
    )
    if lldscaling is None or lldscaling.size == 0:
        has_nonunit_lld = False
        has_lld = True  # matches legacy default lldscaling = np.ones((M, ceil(Nt)))
    else:
        has_nonunit_lld = bool(np.any(lldscaling != 1.0))
        has_lld = bool(np.any(lldscaling != 0))
    has_cd = cdscaling is not None and len(cdscaling) > 0
    has_jd = jdscaling is not None and len(jdscaling) > 0
    _method = options.method if hasattr(options, 'method') else 'default'
    _is_lin = _method in ('lin', 'qdlin')
    multiserver_config = (options.config.multiserver
                          if hasattr(options, 'config') and options.config is not None
                          else 'default')
    cp_flat = np.asarray(classprio).flatten() if (classprio is not None and len(classprio) == K) else None
    interlock_chain = getattr(getattr(options, 'config', None), 'interlock_chain', None)
    if interlock_chain is not None and np.size(interlock_chain) > 0:
        interlock_chain = np.asarray(interlock_chain, dtype=float)
        if interlock_chain.shape != (K, K):
            raise ValueError(f"the interlock matrix is {interlock_chain.shape} but the model has {K} chains")
    else:
        interlock_chain = None
    fcfs_default_mask = [
        k for k in range(M)
        if sched.get(k, SchedStrategy.FCFS) in (SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFSPR)
        and nservers[k] > 0 and not math.isinf(float(nservers[k]))
    ]
    inf_sched_mask = [
        k for k in range(M)
        if sched.get(k, SchedStrategy.FCFS) == SchedStrategy.INF
    ]
    return {
        'sched_eff': sched_eff,
        'has_hol': has_hol,
        'has_priority': has_hol or SchedStrategy.FCFSPRPRIO in sched_eff,
        'has_nonunit_lld': has_nonunit_lld,
        'has_lld': has_lld,
        'has_cd': has_cd,
        'has_jd': has_jd,
        'method': _method,
        'is_lin': _is_lin,
        'multiserver_config': multiserver_config,
        'cp_flat': cp_flat,
        'interlock_chain': interlock_chain,
        'fcfs_default_mask': fcfs_default_mask,
        'inf_sched_mask': inf_sched_mask,
        'ones_M': np.ones(M, dtype=float),
    }


def _build_amvald_pop_ctx(K, Nchain_in, fjauxchain, static_ctx):
    """Precompute population-dependent index sets for _solver_amvald_forward_core."""
    fin_mask = np.isfinite(Nchain_in)
    inf_mask = np.isinf(Nchain_in)
    Nt = float(np.add.reduce(Nchain_in[fin_mask])) if np.any(fin_mask) else 0.0
    if np.all(inf_mask):
        delta = 1.0
    else:
        delta = (Nt - 1.0) / Nt if Nt > 0 else 0.0
    deltaclass = np.zeros_like(Nchain_in, dtype=float)
    valid_mask = fin_mask & (Nchain_in > 0)
    deltaclass[valid_mask] = (Nchain_in[valid_mask] - 1.0) / Nchain_in[valid_mask]
    deltaclass[inf_mask] = 1.0
    deltaclass[Nchain_in == 0] = 0.0
    ocl = np.where(inf_mask)[0]
    ocl_set = set(ocl.tolist())
    ccl = np.where(valid_mask)[0]
    nnzclasses = np.where(Nchain_in > 0)[0]
    if fjauxchain is None:
        ocl_exo, ocl_aux = ocl, np.zeros(0, dtype=int)
    else:
        _aux = np.asarray(fjauxchain, dtype=bool)
        ocl_exo = np.array([r for r in ocl if not (r < _aux.size and _aux[r])], dtype=int)
        ocl_aux = np.array([r for r in ocl if r < _aux.size and _aux[r]], dtype=int)
    sd_by_r = {int(r): nnzclasses[nnzclasses != r] for r in nnzclasses}
    deltaclass_r_map = {}
    for r in nnzclasses:
        ri = int(r)
        dr = np.ones(K, dtype=float)
        dr[ri] = deltaclass[ri]
        deltaclass_r_map[ri] = dr
    nnzclasses_hprio = {}
    nnzclasses_ehprio = {}
    nnzclasses_eprio = {}
    nnzclasses_lprio = {}
    if static_ctx['has_priority']:
        cp = static_ctx['cp_flat']
        if cp is not None:
            for r in nnzclasses:
                prio_r = cp[r]
                nnzclasses_hprio[r] = [c for c in nnzclasses if cp[c] < prio_r]
                nnzclasses_ehprio[r] = [c for c in nnzclasses if cp[c] <= prio_r]
                nnzclasses_eprio[r] = [c for c in nnzclasses if cp[c] == prio_r]
                nnzclasses_lprio[r] = [c for c in nnzclasses if cp[c] > prio_r]
        else:
            nnz_list = list(nnzclasses)
            for r in nnzclasses:
                nnzclasses_hprio[r] = []
                nnzclasses_ehprio[r] = nnz_list
                nnzclasses_eprio[r] = nnz_list
                nnzclasses_lprio[r] = []
    return {
        'Nt': Nt,
        'delta': delta,
        'deltaclass': deltaclass,
        'ocl': ocl,
        'ocl_set': ocl_set,
        'ccl': ccl,
        'nnzclasses': nnzclasses,
        'ocl_exo': ocl_exo,
        'ocl_aux': ocl_aux,
        'sd_by_r': sd_by_r,
        'deltaclass_r_map': deltaclass_r_map,
        'nnzclasses_hprio': nnzclasses_hprio,
        'nnzclasses_ehprio': nnzclasses_ehprio,
        'nnzclasses_eprio': nnzclasses_eprio,
        'nnzclasses_lprio': nnzclasses_lprio,
    }


@_divergence_is_expected
def solver_amvald_forward(
    M: int, K: int,
    nservers: np.ndarray,
    schedparam: Optional[np.ndarray],
    lldscaling: Optional[np.ndarray],
    cdscaling: Optional[list],
    jdscaling: Optional[list],
    sched: Dict[int, int],
    classprio: Optional[np.ndarray],
    gamma: np.ndarray,
    tau: np.ndarray,
    Xchain_ref: Optional[np.ndarray],
    Qchain_in: np.ndarray,
    Xchain_in: np.ndarray,
    Uchain_in: np.ndarray,
    STchain_in: np.ndarray,
    Vchain_in: np.ndarray,
    Nchain_in: np.ndarray,
    options: AmvaldOptions,
    fjauxchain: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Forward step of AMVA-LD: compute waiting times from current estimates.
    """
    return _solver_amvald_forward_core(
        M, K, nservers, schedparam, lldscaling, cdscaling, jdscaling, sched,
        classprio, gamma, tau, Xchain_ref, Qchain_in, Xchain_in, Uchain_in,
        STchain_in, Vchain_in, Nchain_in, options, fjauxchain, None, None
    )


def _solver_amvald_forward_core(
    M: int, K: int,
    nservers: np.ndarray,
    schedparam: Optional[np.ndarray],
    lldscaling: Optional[np.ndarray],
    cdscaling: Optional[list],
    jdscaling: Optional[list],
    sched: Dict[int, int],
    classprio: Optional[np.ndarray],
    gamma: np.ndarray,
    tau: np.ndarray,
    Xchain_ref: Optional[np.ndarray],
    Qchain_in: np.ndarray,
    Xchain_in: np.ndarray,
    Uchain_in: np.ndarray,
    STchain_in: np.ndarray,
    Vchain_in: np.ndarray,
    Nchain_in: np.ndarray,
    options: AmvaldOptions,
    fjauxchain: Optional[np.ndarray] = None,
    static_ctx: Optional[dict] = None,
    pop_ctx: Optional[dict] = None,
    relax: bool = False,
) -> Tuple[np.ndarray, np.ndarray]:
    # Initialize gamma if empty
    if gamma.size == 0:
        gamma = np.zeros((M, K))

    if static_ctx is None:
        static_ctx = _build_amvald_static_ctx(
            M, K, nservers, lldscaling, cdscaling, jdscaling, sched, classprio, options
        )
    if pop_ctx is None:
        pop_ctx = _build_amvald_pop_ctx(K, Nchain_in, fjauxchain, static_ctx)

    Nt = pop_ctx['Nt']
    delta = pop_ctx['delta']
    deltaclass = pop_ctx['deltaclass']
    ocl = pop_ctx['ocl']
    ocl_set = pop_ctx['ocl_set']
    ccl = pop_ctx['ccl']
    nnzclasses = pop_ctx['nnzclasses']
    ocl_exo = pop_ctx['ocl_exo']
    ocl_aux = pop_ctx['ocl_aux']
    nnzclasses_hprio = pop_ctx['nnzclasses_hprio']
    nnzclasses_ehprio = pop_ctx['nnzclasses_ehprio']
    nnzclasses_eprio = pop_ctx['nnzclasses_eprio']
    nnzclasses_lprio = pop_ctx['nnzclasses_lprio']

    if Xchain_ref is None:
        Xchain_ref = Xchain_in

    # Compute arrival queue lengths
    interpTotArvlQlen = np.zeros(M)
    selfArvlQlenSeenByClosed = np.zeros((M, K))
    totArvlQlenSeenByClosed = np.zeros((M, K))
    stationaryQlen = np.zeros((M, K))
    totArvlQlenSeenByOpen = np.zeros((K, M))  # (r, k) order for open classes
    has_hol = static_ctx['has_hol']
    if has_hol:
        totArvlQlenSeenByOpen_HOL = np.zeros((K, M))
        totArvlQlenSeenByClosed_HOL = np.zeros((M, K))
    else:
        totArvlQlenSeenByOpen_HOL = None
        totArvlQlenSeenByClosed_HOL = None

    # PER-ROW SUMS, NOT ONE AXIS REDUCTION (bit-identical to per-row np.sum).
    _add = np.add.reduce
    sumQ = np.zeros(M)
    if len(nnzclasses) == K and len(ccl) == K and len(ocl_aux) == 0 and len(ocl_exo) == 0:
        _Qnnz = Qchain_in
        for k in range(M):
            sumQk = float(_add(Qchain_in[k]))
            sumQ[k] = sumQk
            interpTotArvlQlen[k] = delta * sumQk
    else:
        _Qnnz = np.ascontiguousarray(Qchain_in[:, nnzclasses])
        _Qccl = np.ascontiguousarray(Qchain_in[:, ccl])
        _Qaux = np.ascontiguousarray(Qchain_in[:, ocl_aux])
        _Qexo = np.ascontiguousarray(Qchain_in[:, ocl_exo])
        for k in range(M):
            sumQk = float(_add(_Qnnz[k]))
            sumQ[k] = sumQk
            interpTotArvlQlen[k] = (delta * (float(_add(_Qccl[k]))
                                             + float(_add(_Qaux[k])))
                                    + float(_add(_Qexo[k])))

    if len(nnzclasses) > 0:
        if len(nnzclasses) == K:
            _dq = deltaclass * _Qnnz
            selfArvlQlenSeenByClosed = _dq
            totArvlQlenSeenByClosed = (_dq + sumQ[:, None]) - _Qnnz
            stationaryQlen = _Qnnz
            totArvlQlenSeenByOpen[:] = sumQ[None, :]
        else:
            _dq = deltaclass[nnzclasses] * _Qnnz
            selfArvlQlenSeenByClosed[:, nnzclasses] = _dq
            totArvlQlenSeenByClosed[:, nnzclasses] = (_dq + sumQ[:, None]) - _Qnnz
            stationaryQlen[:, nnzclasses] = _Qnnz
            totArvlQlenSeenByOpen[nnzclasses, :] = sumQ[None, :]

    if has_hol:
        for k in range(M):
            if sched.get(k, SchedStrategy.FCFS) != SchedStrategy.HOL:
                continue
            for r in nnzclasses:
                ehprio = nnzclasses_ehprio.get(r, list(nnzclasses))
                ehprio_without_r = [c for c in ehprio if c != r]
                totArvlQlenSeenByOpen_HOL[r, k] = np.sum(Qchain_in[k, ehprio])
                totArvlQlenSeenByClosed_HOL[k, r] = (deltaclass[r] * Qchain_in[k, r] +
                                                     np.sum(Qchain_in[k, ehprio_without_r]))

    # Compute LLD term (skip allocation & pfqn_lldfun when lldscaling is empty/all-ones)
    _method = static_ctx['method']
    _is_lin = static_ctx['is_lin']
    if static_ctx['has_nonunit_lld']:
        if _is_lin and len(nnzclasses) > 0 and len(ccl) > 0 and gamma.ndim == 3:
            lldterm = np.ones((M, K))
            for r in nnzclasses:
                gcorr = Nchain_in[ccl] @ gamma[r, :, ccl] - gamma[r, :, r]
                lldterm[:, r] = pfqn_lldfun(1 + interpTotArvlQlen + gcorr, lldscaling)
        else:
            lldterm = pfqn_lldfun(1 + interpTotArvlQlen, lldscaling)
    else:
        lldterm = static_ctx['ones_M']

    # Compute multi-server term based on config.multiserver setting
    multiserver_config = static_ctx['multiserver_config']

    if multiserver_config == 'seidmann':
        msterm = np.ones(M) / nservers
        msterm[msterm == 0] = 1  # infinite server case
    elif multiserver_config == 'suri':
        msterm = static_ctx['ones_M'].copy()
    else:
        if len(ccl) > 0 and gamma.size > 0 and Nt > 0:
            if _is_lin and gamma.ndim == 3:
                if len(ccl) == 1:
                    r0 = int(ccl[0])
                    g_mean = ((Nt - 1.0) / Nt) * Nchain_in[r0] * gamma[r0, :, r0]
                else:
                    g = np.zeros((len(ccl), M))
                    for r in ccl:
                        g = g + ((Nt - 1) / Nt) * Nchain_in[r] * gamma[ccl, :, r]
                    g_mean = np.mean(g, axis=0)
                msterm = pfqn_lldfun(1 + interpTotArvlQlen + g_mean, None, nservers)
            else:
                g = np.zeros(M)
                for r in ccl:
                    g = g + (Nt - 1) * gamma[r, :]
                g_mean = np.mean(g)
                msterm = pfqn_lldfun(1 + interpTotArvlQlen + g_mean, None, nservers)
        else:
            msterm = pfqn_lldfun(1 + interpTotArvlQlen, None, nservers)

        if multiserver_config == 'default':
            for k in static_ctx['fcfs_default_mask']:
                msterm[k] = 1.0 / nservers[k]

    for k in static_ctx['inf_sched_mask']:
        msterm[k] = 1.0

    # Compute class-dependent scaling term (cdterm)
    has_cd = static_ctx['has_cd']
    cdterm = None
    if has_cd:
        cdterm = np.ones((M, K))
        for r in nnzclasses:
            if r not in ocl_set:
                nvec = 1 + selfArvlQlenSeenByClosed
                if _is_lin and gamma.ndim == 3:
                    nvec = nvec + ((Nchain_in[r] - 1) * gamma[r, :, r])[:, None]
                cdterm[:, r] = pfqn_cdfun(nvec, cdscaling, r)
            else:
                cdterm[:, r] = pfqn_cdfun(1 + stationaryQlen, cdscaling, r)

    # Compute joint-dependent scaling term (jdterm)
    has_jd = static_ctx['has_jd']
    jdterm = None
    if has_jd:
        jdterm = np.ones((M, K))
        for r in nnzclasses:
            nvec = stationaryQlen.copy()
            if r not in ocl_set:
                nvec[:, r] = 1.0 + selfArvlQlenSeenByClosed[:, r]
                if _is_lin and gamma.ndim == 3:
                    nvec[:, r] = nvec[:, r] + (Nchain_in[r] - 1) * gamma[r, :, r]
            else:
                nvec[:, r] = 1.0 + stationaryQlen[:, r]
            jdterm[:, r] = pfqn_jdfun(nvec, jdscaling, r)

    # Compute Suri correction factor per station
    suriFactor = None
    if multiserver_config == 'suri':
        suriFactor = np.ones(M)
        suri_alpha = 4.464
        suri_beta = 0.676
        for k in range(M):
            c = nservers[k]
            if c > 1 and np.isfinite(c):
                rho_k = min(np.nansum(Uchain_in[k, :]) / c, 1 - options.tol)
                if rho_k > 0:
                    suriFactor[k] = rho_k ** (suri_alpha * (c ** suri_beta - 1)) / c
                else:
                    suriFactor[k] = 1.0 / c
            elif np.isinf(c) or c == 0:
                suriFactor[k] = 0.0

    # Compute effective service times
    Wchain = np.zeros((M, K))
    STeff = np.zeros((M, K))

    _lld2d = lldterm.ndim == 2
    if not has_cd and not has_jd:
        if not _lld2d and len(nnzclasses) == K:
            STeff = (STchain_in * lldterm[:, None]) * msterm[:, None]
        else:
            for r in nnzclasses:
                lld_r = lldterm[:, r] if _lld2d else lldterm
                STeff[:, r] = (STchain_in[:, r] * lld_r) * msterm
    else:
        for r in nnzclasses:
            lld_r = lldterm[:, r] if _lld2d else lldterm
            v = (STchain_in[:, r] * lld_r) * msterm
            if has_cd:
                v = v * cdterm[:, r]
            if has_jd:
                v = v * jdterm[:, r]
            STeff[:, r] = v

    # Port of solver_amvald_forward.m:174-240 (Wang-Sevcik qli/fli)
    if _method in ('qli', 'fli'):
        infset = [k for k in range(M)
                  if sched.get(k, SchedStrategy.FCFS) == SchedStrategy.INF
                  or math.isinf(float(nservers[k]))]
        for k in range(M):
            sched_k = sched.get(k, SchedStrategy.FCFS)
            for r in nnzclasses:
                if sched_k == SchedStrategy.HOL:
                    cls = nnzclasses_ehprio.get(r, list(nnzclasses))
                else:
                    cls = nnzclasses
                sumQk_cls = float(np.sum(Qchain_in[k, cls]))
                if Nchain_in[r] == 1:
                    totArvlQlenSeenByClosed[k, r] = sumQk_cls - Qchain_in[k, r]
                else:
                    qlinum = STeff[k, r] * (1 + sumQk_cls - Qchain_in[k, r])
                    qliden = float(np.sum(STeff[infset, r])) if len(infset) > 0 else 0.0
                    for m in range(M):
                        qliden += STeff[m, r] * (1 + float(np.sum(Qchain_in[m, cls])) - Qchain_in[m, r])
                    ratio = (qlinum / qliden) if qliden != 0 else 0.0
                    if _method == 'qli':
                        totArvlQlenSeenByClosed[k, r] = (
                            sumQk_cls - (1.0 / (Nchain_in[r] - 1)) * (Qchain_in[k, r] - ratio))
                    else:  # 'fli'
                        totArvlQlenSeenByClosed[k, r] = (
                            sumQk_cls - (2.0 / Nchain_in[r]) * Qchain_in[k, r] + ratio)

    # Interlocked flow (Franks 1999, Eq. 4.7)
    _ILchain = static_ctx['interlock_chain']
    if _ILchain is not None:
        for k in range(M):
            for r in nnzclasses:
                ilqlen = 0.0
                for sIl in nnzclasses:
                    if sIl != r:
                        ilqlen += _ILchain[r, sIl] * Qchain_in[k, sIl]
                if ilqlen > 0:
                    totArvlQlenSeenByClosed[k, r] = max(selfArvlQlenSeenByClosed[k, r],
                                                        totArvlQlenSeenByClosed[k, r] - ilqlen)
                    if has_hol:
                        totArvlQlenSeenByClosed_HOL[k, r] = max(selfArvlQlenSeenByClosed[k, r],
                                                                totArvlQlenSeenByClosed_HOL[k, r] - ilqlen)

    # Compute waiting times based on scheduling strategy
    sched_eff = static_ctx['sched_eff']
    has_lld = static_ctx['has_lld']
    sd_by_r = pop_ctx['sd_by_r']
    deltaclass_r_map = pop_ctx['deltaclass_r_map']
    for ir, r in enumerate(nnzclasses):
        ri = int(r)
        sd = sd_by_r[ri]
        deltaclass_r = deltaclass_r_map[ri]
        r_is_open = ri in ocl_set

        for k in range(M):
            sched_k = sched_eff[k]

            if sched_k == SchedStrategy.EXT:
                Wchain[k, r] = 0.0

            elif sched_k == SchedStrategy.INF:
                Wchain[k, r] = STeff[k, r]

            elif sched_k == SchedStrategy.PS:
                method = _method

                if method in ('qd', 'lin', 'qdlin'):
                    if multiserver_config == 'seidmann':
                        ns = nservers[k]
                        Wchain[k, r] = STeff[k, r] * (ns - 1) if ns > 1 and not math.isinf(float(ns)) else 0.0
                        if r_is_open:
                            Wchain[k, r] += STeff[k, r] * (1 + totArvlQlenSeenByOpen[r, k])
                        else:
                            if _is_lin and gamma.ndim == 3 and len(ccl) > 0:
                                gamma_correction = (Nchain_in[ccl[0]] * gamma[r, k, ccl[0]] - gamma[r, k, r]) if len(ccl) == 1 else (np.dot(Nchain_in[ccl], gamma[r, k, ccl]) - gamma[r, k, r])
                            else:
                                gamma_correction = (Nt - 1) * gamma[r, k] if gamma.ndim == 2 and r < gamma.shape[0] and k < gamma.shape[1] else 0.0
                            wait_factor = max(options.tol, 1 + totArvlQlenSeenByClosed[k, r] + gamma_correction)
                            Wchain[k, r] += STeff[k, r] * wait_factor
                    elif multiserver_config == 'suri':
                        if r_is_open:
                            Wchain[k, r] = STeff[k, r] * (1 + totArvlQlenSeenByOpen[r, k] * suriFactor[k])
                        else:
                            if _is_lin and gamma.ndim == 3 and len(ccl) > 0:
                                gamma_correction = (Nchain_in[ccl[0]] * gamma[r, k, ccl[0]] - gamma[r, k, r]) if len(ccl) == 1 else (np.dot(Nchain_in[ccl], gamma[r, k, ccl]) - gamma[r, k, r])
                            else:
                                gamma_correction = (Nt - 1) * gamma[r, k] if gamma.ndim == 2 and r < gamma.shape[0] and k < gamma.shape[1] else 0.0
                            Wchain[k, r] = STeff[k, r] * (1 + (totArvlQlenSeenByClosed[k, r] + gamma_correction) * suriFactor[k])
                    else:
                        if r_is_open:
                            Wchain[k, r] = STeff[k, r] * (1 + totArvlQlenSeenByOpen[r, k])
                        else:
                            if _is_lin and gamma.ndim == 3 and len(ccl) > 0:
                                gamma_correction = (Nchain_in[ccl[0]] * gamma[r, k, ccl[0]] - gamma[r, k, r]) if len(ccl) == 1 else (np.dot(Nchain_in[ccl], gamma[r, k, ccl]) - gamma[r, k, r])
                            else:
                                gamma_correction = (Nt - 1) * gamma[r, k] if gamma.ndim == 2 and r < gamma.shape[0] and k < gamma.shape[1] else 0.0
                            wait_factor = max(options.tol, 1 + totArvlQlenSeenByClosed[k, r] + gamma_correction)
                            Wchain[k, r] = STeff[k, r] * wait_factor
                else:
                    if multiserver_config == 'seidmann':
                        ns = nservers[k]
                        Wchain[k, r] = STeff[k, r] * (ns - 1) if ns > 1 and not math.isinf(float(ns)) else 0.0
                        if r_is_open:
                            Wchain[k, r] += STeff[k, r] * (1 + totArvlQlenSeenByOpen[r, k])
                        else:
                            gamma_correction = (Nt - 1) * gamma[r, k] if gamma.ndim == 2 and r < gamma.shape[0] and k < gamma.shape[1] else 0.0
                            Wchain[k, r] += STeff[k, r] * (1 + totArvlQlenSeenByClosed[k, r] + gamma_correction)
                    elif multiserver_config == 'suri':
                        if r_is_open:
                            Wchain[k, r] = STeff[k, r] * (1 + totArvlQlenSeenByOpen[r, k] * suriFactor[k])
                        else:
                            gamma_correction = (Nt - 1) * gamma[r, k] if gamma.ndim == 2 and r < gamma.shape[0] and k < gamma.shape[1] else 0.0
                            Wchain[k, r] = STeff[k, r] * (1 + (totArvlQlenSeenByClosed[k, r] + gamma_correction) * suriFactor[k])
                    else:
                        if r_is_open:
                            Wchain[k, r] = STeff[k, r] * (1 + totArvlQlenSeenByOpen[r, k])
                        else:
                            gamma_correction = (Nt - 1) * gamma[r, k] if gamma.ndim == 2 and r < gamma.shape[0] and k < gamma.shape[1] else 0.0
                            Wchain[k, r] = STeff[k, r] * (1 + totArvlQlenSeenByClosed[k, r] + gamma_correction)

            elif sched_k == SchedStrategy.DPS:
                # DPS: matches solver_amvald_forward.m:383-403
                w = schedparam if schedparam is not None else np.ones((M, K))

                # Multi-server DPS (Seidmann): STeff already has 1/nservers(k);
                # serial think-time correction is STeff*(nservers-1).
                w_base = STeff[k, r] * (nservers[k] - 1) if nservers[k] > 1 else 0.0

                # Base response time for own class (arrival sees itself)
                if r in ocl:
                    Wchain[k, r] = w_base + STeff[k, r] * (1 + stationaryQlen[k, r])
                else:
                    Wchain[k, r] = w_base + STeff[k, r] * (1 + selfArvlQlenSeenByClosed[k, r])

                # Add slowdown from other classes (sd = other classes)
                for s in sd:
                    w_s = w[k, s] if k < w.shape[0] and s < w.shape[1] else 1.0
                    w_r = w[k, r] if k < w.shape[0] and r < w.shape[1] else 1.0

                    if w_s == w_r:
                        # Equal weights: treat like PS
                        Wchain[k, r] += STeff[k, r] * stationaryQlen[k, s]
                    elif w_r > 0:
                        # Weight ratio scaling: contribution proportional to w_s/w_r
                        Wchain[k, r] += STeff[k, r] * stationaryQlen[k, s] * w_s / w_r

            elif sched_k in [SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFSPR]:
                # FCFS-type stations (MATLAB solver_amvald_forward.m lines 366-438)
                if STeff[k, r] > 0:
                    ns = nservers[k]

                    # Compute multiserver correction Bk (MATLAB lines 370-380)
                    if ns > 1 and not np.isinf(ns):
                        rho_sum = _add(deltaclass_r * Xchain_in * Vchain_in[k, :] * STeff[k, :], axis=None)
                        # all-servers-busy probability is a property of the station, so it reads the TOTAL utilization;
                        # per-class rho_r^(c-1) vanishes with K classes and lets the station exceed capacity
                        # NOT Rolia's U^c (MOL as in Franks-Woodside MASCOTS'04 eq. 5): steeper at U=1, the fixed point
                        # stops converging on a saturated station (see _kb/06-solver-catalog.md, Bk bullet)
                        if rho_sum < 0.75:
                            bk = rho_sum
                        else:
                            # Bk is P(all servers busy): a transient rho_sum > 1 must not be raised to ns-1
                            # (it diverged a saturated station, see _kb/06-solver-catalog.md)
                            bk = min(rho_sum, 1.0) ** (ns - 1)
                        # Bk is one value for every class, so it is carried as
                        # the scalar bk (a product with it is bit-identical to
                        # one with np.full(K, bk)); a non-finite one reads as 1
                        if not np.isfinite(bk):
                            bk = 1.0
                    else:
                        bk = 1.0

                    # Check for single-server with load-dependent scaling (MATLAB lines 382-405)
                    if ns == 1 and (has_lld or has_cd):
                        # Single-server LD: simple formula (MATLAB lines 390-404)
                        Wchain[k, r] = STeff[k, r]
                        if r in ocl:
                            Wchain[k, r] += (STeff[k, r] * stationaryQlen[k, r] +
                                            np.sum(STeff[k, sd] * stationaryQlen[k, sd]))
                        else:
                            Wchain[k, r] += (STeff[k, r] * selfArvlQlenSeenByClosed[k, r] +
                                            np.sum(STeff[k, sd] * stationaryQlen[k, sd]))
                    else:
                        # Multiserver or non-LD: depends on config (MATLAB lines 407-437)
                        if multiserver_config == 'softmin':
                            # Softmin: own service is the full S = STeff/msterm; of the n_B jobs found, softmin(n,c)-1 hold
                            # other servers, so only (n_B+1-softmin)/n_B of the backlog queues. One class: S(1+n_B)/softmin
                            selfQ = stationaryQlen[k, r] if r in ocl else selfArvlQlenSeenByClosed[k, r]
                            nB = selfQ + np.sum(stationaryQlen[k, sd])
                            Wq = STeff[k, r] * selfQ + np.sum(STeff[k, sd] * stationaryQlen[k, sd])
                            Wchain[k, r] = STeff[k, r] / msterm[k]
                            if nB > 0:
                                Wchain[k, r] += Wq * max(0.0, nB + 1.0 - 1.0 / msterm[k]) / nB
                        elif multiserver_config == 'suri':
                            # Suri multiserver: W = S * (1 + L_m * suriFactor)
                            Wchain[k, r] = STeff[k, r]
                            if r in ocl:
                                L_m = deltaclass[r] * stationaryQlen[k, r] + np.sum(stationaryQlen[k, sd])
                                Wchain[k, r] += STeff[k, r] * L_m * suriFactor[k]
                            else:
                                L_m = selfArvlQlenSeenByClosed[k, r] + np.sum(stationaryQlen[k, sd])
                                Wchain[k, r] += STeff[k, r] * L_m * suriFactor[k]
                        else:
                            # Seidmann/default: has (ns-1) correction (MATLAB lines 422-436)
                            Wchain[k, r] = STeff[k, r] * (ns - 1) if ns > 1 else 0.0
                            Wchain[k, r] += STeff[k, r]
                            if r in ocl:
                                Wchain[k, r] += (STeff[k, r] * deltaclass[r] * stationaryQlen[k, r] * bk +
                                                _add(STeff[k, sd] * bk * stationaryQlen[k, sd], axis=None))
                            else:
                                Wchain[k, r] += (STeff[k, r] * selfArvlQlenSeenByClosed[k, r] * bk +
                                                _add(STeff[k, sd] * bk * stationaryQlen[k, sd], axis=None))

            elif sched_k == SchedStrategy.FCFSPRPRIO:
                # Preemptive-resume priority (PRIOMVA). Chandy-Lakshmi [ChaL83]
                # applied where it was derived: a job in service IS preempted by a
                # higher-priority arrival. Two terms separate this arm from HOL below.
                #  (a) no non-preemptive residual -- the lower-priority job found in
                #      service is preempted, so it delays nobody;
                #  (b) the tagged job's OWN service is interrupted too, so it is
                #      scaled by 1/(1-sigma_{k-1}) as well as the queued work.
                # Together: E[T_k] = E[S_k]/(1-sigma_{k-1}) + <queued>/(1-sigma_{k-1}).
                # Port of matlab/src/solvers/MVA/solver_amvald_forward.m (FCFSPRPRIO arm).
                if STeff[k, r] > 0:
                    ns = nservers[k]
                    if ns > 1 and not np.isinf(ns):
                        raise LineUnsupportedValueError(
                            f"Station {k} uses FCFSPRPRIO with {int(ns)} servers. The "
                            "preemptive-resume priority arm (priomva) is implemented for "
                            "single-server stations only; use SolverCTMC or SolverSSA for "
                            "multiserver PRS.", error_id='LINE:unsupported:MultiServer')

                    tol = options.tol if hasattr(options, 'tol') and options.tol else 1e-6

                    # higher-priority utilization seen at the arrival instant
                    UHigherPrio = 0.0
                    for h in nnzclasses_hprio.get(r, []):
                        UHigherPrio += Vchain_in[k, h] * STeff[k, h] * (Xchain_ref[h] + tau[r, h])
                    prioScaling = min(max(tol, 1.0 - UHigherPrio), 1.0 - tol)

                    # work of EQUAL OR HIGHER priority already queued ahead
                    sdprio = [c for c in nnzclasses_ehprio.get(r, []) if c != r]
                    sdprioQlen = float(np.sum(STeff[k, sdprio] * stationaryQlen[k, sdprio])) if sdprio else 0.0
                    if r in ocl:
                        queuedAhead = STeff[k, r] * stationaryQlen[k, r] + sdprioQlen
                    else:
                        queuedAhead = STeff[k, r] * selfArvlQlenSeenByClosed[k, r] + sdprioQlen

                    Wchain[k, r] = (STeff[k, r] + queuedAhead) / prioScaling

            elif sched_k == SchedStrategy.HOL:
                # Head of Line (Priority) scheduling - matches MATLAB solver_amvald_forward.m
                if STeff[k, r] > 0:
                    ns = nservers[k]
                    hprio = nnzclasses_hprio.get(r, [])
                    lprio = nnzclasses_lprio.get(r, [])
                    # Work of EQUAL OR HIGHER priority queued ahead of the arriving job. It is
                    # disjoint from the 1/prioScaling inflation, which counts only the higher
                    # priority work that overtakes the job while it waits.
                    sdprio = [c for c in nnzclasses_ehprio.get(r, []) if c != r]

                    tol = options.tol if hasattr(options, 'tol') and options.tol else 1e-6
                    # softmin and suri leave STeff above S/c, so the priority utilization and residual use the per-server time
                    STps = STeff[k, :]
                    if ns > 1 and np.isfinite(ns) and multiserver_config in ('softmin', 'suri'):
                        STps = STeff[k, :] / msterm[k] / ns
                    UHigherPrio = 0.0
                    for h in hprio:
                        if options.config.np_priority == 'shadow':  # Sevcik's shadow server
                            UHigherPrio += Vchain_in[k, h] * STps[h] * Xchain_ref[h]
                        else:  # Chandy-Lakshmi [ChaL83], arrival-instant utilization form of Eager-Lipscomb [EagL88]
                            UHigherPrio += Vchain_in[k, h] * STps[h] * (Xchain_ref[h] + tau[r, h])

                    # MATLAB: prioScaling = min([max([options.tol,1-UHigherPrio]),1-options.tol])
                    prioScaling = max(tol, 1.0 - UHigherPrio)
                    prioScaling = min(prioScaling, 1.0 - tol)

                    if ns == 1 or np.isinf(ns):
                        # Non-preemptive residual: the job found in service may have strictly
                        # lower priority and is not preempted, so it is in neither sum above
                        npResidual = 0.0
                        for l in lprio:
                            npResidual += (Vchain_in[k, l] * STeff[k, l] * (Xchain_ref[l] + tau[r, l])
                                           * STeff[k, l])
                        sdprioQlen = float(np.sum(STeff[k, sdprio] * stationaryQlen[k, sdprio])) if sdprio else 0.0

                        # Single server
                        Wchain[k, r] = STeff[k, r]  # own service is not overtaken
                        if r in ocl:
                            # Open class: use stationaryQlen
                            Wchain[k, r] += (STeff[k, r] * stationaryQlen[k, r] + sdprioQlen + npResidual) / prioScaling
                        else:
                            # Closed class: use selfArvlQlenSeenByClosed
                            Wchain[k, r] += (STeff[k, r] * selfArvlQlenSeenByClosed[k, r] + sdprioQlen + npResidual) / prioScaling
                    else:
                        # Multi-server, per multiserver rule as in MATLAB; use
                        # deltaclass, not deltaclass_r, for HOL priority.
                        # softmin: STeff already divides by softmin(n, c), so Bk takes no /ns
                        # all-servers-busy is a station property: Bk reads the TOTAL utilization, the same for every class.
                        # default/seidmann use the FCFS factor itself (arrival discount on r only, power ns-1, STeff already
                        # per server), so a station whose classes all tie in priority reproduces FCFS exactly
                        if multiserver_config == 'softmin':
                            util_tot = float(np.sum(deltaclass * Xchain_in * Vchain_in[k, :] * STeff[k, :]))
                        else:
                            util_tot = float(np.sum(deltaclass_r * Xchain_in * Vchain_in[k, :] * STeff[k, :]))
                        if multiserver_config == 'suri':
                            Bk = np.ones(K)  # not used; suriFactor handles the multiserver correction
                        elif util_tot < 0.75:
                            Bk = np.full(K, util_tot)  # light load: Bk = utilization
                        else:
                            # High load case: power of ns (Rolia) for softmin, ns-1 as at FCFS otherwise
                            Bk = np.full(K, min(util_tot, 1.0) ** ns if multiserver_config == 'softmin' else min(util_tot, 1.0) ** (ns - 1))
                        Bk = np.where(np.isfinite(Bk), Bk, 1.0)

                        npResidual = 0.0
                        for l in lprio:
                            npResidual += (Vchain_in[k, l] * STps[l] * (Xchain_ref[l] + tau[r, l])
                                           * STps[l] * Bk[l])
                        sdprioQlenBk = float(np.sum(STeff[k, sdprio] * Bk[sdprio] * stationaryQlen[k, sdprio])) if sdprio else 0.0
                        sdprioQlen = float(np.sum(STeff[k, sdprio] * stationaryQlen[k, sdprio])) if sdprio else 0.0
                        ownQlen = stationaryQlen[k, r] if r in ocl else selfArvlQlenSeenByClosed[k, r]

                        if multiserver_config == 'softmin':
                            # own service is the full S (STeff/msterm): only the backlog sees softmin(n, c), discounted by Bk
                            Wchain[k, r] = STps[r] * ns
                            Wchain[k, r] += (STeff[k, r] * ownQlen * Bk[r] + sdprioQlenBk + npResidual) / prioScaling
                        elif multiserver_config == 'suri':
                            Wchain[k, r] = STeff[k, r]
                            Wchain[k, r] += ((STeff[k, r] * ownQlen + sdprioQlen) * suriFactor[k] + npResidual) / prioScaling
                        else:
                            # Multi-server correction with serial think time
                            # (1/nservers term already in STeff via msterm)
                            Wchain[k, r] = STeff[k, r] * (ns - 1)
                            Wchain[k, r] += STeff[k, r]  # own service is not overtaken
                            Wchain[k, r] += (STeff[k, r] * ownQlen * Bk[r] + sdprioQlenBk + npResidual) / prioScaling

            else:
                # Default: same as FCFS
                Wchain[k, r] = STeff[k, r] * (1 + selfArvlQlenSeenByClosed[k, r])

    # Fixed-point-preserving relaxation at a loaded FCFS multiserver station, only
    # on solver_amvald's rerun of a non-converged solve (relax=True; MATLAB
    # solver_amvald_forward.m). Near saturation Bk = min(U,1)^(c-1) makes W so steep
    # in the throughput that the loop's 0.5 under-relaxation cycles, so W moves from
    # the Q_in/(X_in V) of the previous iterate towards the new value by
    # theta = 1/(1 + (c-1) min(U,1)^(c-1)). Every fixed point has Q = X V W, so the
    # fixed points do not move; only the path to them does.
    if relax and multiserver_config in ('default', 'seidmann'):
        for k in range(M):
            ns = float(nservers[k])
            if not (np.isfinite(ns) and ns > 1):
                continue
            if sched.get(k, SchedStrategy.FCFS) not in (SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFSPR):
                continue
            Uk = float(np.sum(Xchain_in[nnzclasses] * Vchain_in[k, nnzclasses] * STeff[k, nnzclasses]))
            if Uk >= 0.75:
                theta = 1.0 / (1.0 + (ns - 1) * min(Uk, 1.0) ** (ns - 1))
                for r in ccl:
                    if Xchain_in[r] > 0 and Vchain_in[k, r] > 0:
                        Wprev = Qchain_in[k, r] / (Xchain_in[r] * Vchain_in[k, r])
                        Wchain[k, r] = Wprev + theta * (Wchain[k, r] - Wprev)

    return Wchain, STeff


@_divergence_is_expected
def _fj_aux_chain_mask(sn, K: int) -> Optional[np.ndarray]:
    """(K,) mask of chains made up ENTIRELY of MMT auxiliary open classes.

    `sn.fjauxclass` is set by ModelAdapter.mmt on the transformed model only, so
    this is None for every model the user actually wrote, and the caller then
    behaves exactly as before.
    """
    aux = getattr(sn, 'fjauxclass', None)
    if aux is None:
        return None
    aux = np.asarray(aux, dtype=bool).ravel()
    if not aux.any():
        return None
    chains = np.asarray(sn.chains)
    mask = np.zeros(K, dtype=bool)
    for c in range(K):
        if chains.ndim == 2:
            members = np.where(chains[c, :] > 0)[0]
        else:
            members = np.where(chains.ravel() == c)[0]
        members = members[members < aux.size]
        if members.size and bool(np.all(aux[members])):
            mask[c] = True
    return mask


def _refuse_mixed_priority_chains(sn, sched) -> None:
    """Refuse a chain mixing priority levels when a station uses a priority discipline.

    The priority arms (HOL, FCFSPRPRIO) carry ONE priority per chain, so a chain whose
    classes have different priorities (class switching across priority levels) would be
    answered for its highest level alone, silently. Mirrors MATLAB
    ``SolverMVA.supportsPreemptivePriority``.
    """
    prio = getattr(sn, 'classprio', None)
    if prio is None or not sched:
        return
    prio_sched = (SchedStrategy.HOL, SchedStrategy.FCFSPRPRIO)
    stations = [i for i, s in sched.items() if s in prio_sched]
    if not stations:
        return
    prio = np.asarray(prio, dtype=float).flatten()
    chains = np.asarray(sn.chains)
    for c in range(int(sn.nchains)):
        if chains.ndim == 2:
            members = np.where(chains[c, :] > 0)[0]
        else:
            members = np.where(chains.ravel() == c)[0]
        members = members[members < prio.size]
        if np.unique(prio[members]).size > 1:
            raise LineUnsupportedError(
                f'Chain {c + 1} mixes classes of different priority (class switching across '
                f'priority levels) and station {min(stations) + 1} uses a priority discipline. '
                'The MVA priority arms carry one priority per chain; use SolverCTMC, SolverSSA '
                'or SolverJMT.', error_id='LINE:unsupported:Structure')


def _chain_priorities(sn, K: int) -> Optional[np.ndarray]:
    """Priority of each chain: the highest priority (lowest value) among its classes.

    The forward pass is indexed by CHAIN, and a class-length vector was dropped there
    whenever class switching merged classes, silently serving HOL/PRIO as FCFS.
    """
    prio = getattr(sn, 'classprio', None)
    if prio is None:
        return None
    prio = np.asarray(prio, dtype=float).flatten()
    chains = np.asarray(sn.chains)
    out = np.zeros(K)
    for c in range(K):
        if chains.ndim == 2:
            members = np.where(chains[c, :] > 0)[0]
        else:
            members = np.where(chains.ravel() == c)[0]
        members = members[members < prio.size]
        if members.size:
            out[c] = np.min(prio[members])
    return out


def solver_amvald(
    sn,  # NetworkStruct
    Lchain: np.ndarray,
    STchain: np.ndarray,
    Vchain: np.ndarray,
    alpha: np.ndarray,
    Nchain: np.ndarray,
    SCVchain: np.ndarray,
    refstatchain: np.ndarray,
    options: Optional[AmvaldOptions] = None,
    _relax: bool = False,
) -> AmvaldResult:
    """
    Approximate MVA for Load-Dependent networks (AMVA-LD).

    Implements iterative approximate MVA with under-relaxation for
    load-dependent queueing networks.

    Args:
        sn: Network structure
        Lchain: Demands per chain (M x K)
        STchain: Service times per chain (M x K)
        Vchain: Visit ratios per chain (M x K)
        alpha: Class-to-chain mapping
        Nchain: Population per chain (K,)
        SCVchain: Squared coefficient of variation (M x K)
        refstatchain: Reference station per chain (K,)
        options: Solver options

    Returns:
        AmvaldResult with Q, U, R, T, C, X, lG, totiter
    """
    if options is None:
        options = AmvaldOptions()
    # _relax is internal: set only by the saturation rerun at the end of this function
    _options_in = options

    M = sn.nstations
    K = sn.nchains

    Nchain = np.asarray(Nchain).flatten()
    Nt = np.sum(Nchain[np.isfinite(Nchain)])

    # Which chains are open only because the fork-join transform made them so.
    # A chain qualifies when EVERY class in it is an MMT auxiliary class: the
    # transform gives the auxiliaries a chain of their own, and a chain mixing
    # the two would carry real exogenous traffic that must not be deflated.
    fjauxchain = _fj_aux_chain_mask(sn, K)

    # Method selection: convert 'default' to appropriate method
    # (MATLAB solver_amva.m lines 46-55)
    nservers_arr = np.asarray(sn.nservers).flatten() if sn.nservers is not None else np.ones(M)
    method = options.method
    if method in ('default', 'amva'):
        if Nt <= 2 or np.any(Nchain[np.isfinite(Nchain)] < 1):
            method = 'qd'
        else:
            finite_servers = nservers_arr[np.isfinite(nservers_arr)]
            max_servers = int(np.max(finite_servers)) if len(finite_servers) > 0 else 1
            if max_servers == 1:
                method = 'egflin'  # Single server model
            else:
                method = 'lin'     # Multiserver model
    # Update options.method for gamma/tau initialization check
    options = AmvaldOptions(
        method=method,
        iter_tol=options.iter_tol,
        iter_max=options.iter_max,
        tol=options.tol,
        verbose=options.verbose,
        init_sol=getattr(options, 'init_sol', None),
        config=options.config
    )

    delta = (Nt - 1) / Nt if Nt > 0 else 0.0
    # Compute deltaclass safely, handling inf and zero cases before division
    deltaclass = np.zeros_like(Nchain)
    valid_mask = np.isfinite(Nchain) & (Nchain > 0)
    deltaclass[valid_mask] = (Nchain[valid_mask] - 1) / Nchain[valid_mask]
    deltaclass[np.isinf(Nchain)] = 1.0
    deltaclass[Nchain <= 0] = 0.0

    tol = options.iter_tol
    nservers = np.asarray(sn.nservers).flatten() if sn.nservers is not None else np.ones(M)
    schedparam = np.asarray(sn.schedparam) if hasattr(sn, 'schedparam') and sn.schedparam is not None else None
    lldscaling = sn.lldscaling if hasattr(sn, 'lldscaling') and sn.lldscaling is not None else None
    cdscaling = sn.cdscaling if hasattr(sn, 'cdscaling') and sn.cdscaling is not None else None
    jdscaling = sn.jdscaling if hasattr(sn, 'jdscaling') and sn.jdscaling is not None else None

    # sn.sched can be dict/ndarray/None; normalize SchedStrategy values since
    # they may come from a different enum class instance (different import path).
    if hasattr(sn, 'sched') and sn.sched is not None:
        if isinstance(sn.sched, dict):
            # Normalize all values to the local SchedStrategy enum
            sched = {k: _normalize_sched_strategy(v) for k, v in sn.sched.items()}
        elif hasattr(sn.sched, '__iter__') and not isinstance(sn.sched, str):
            # Convert array of strings to dict
            sched = {}
            for i, s in enumerate(sn.sched):
                if s is not None:
                    if isinstance(s, str):
                        # Map string names to SchedStrategy enum values
                        sched_map = {
                            'INF': SchedStrategy.INF,
                            'FCFS': SchedStrategy.FCFS,
                            'SIRO': SchedStrategy.SIRO,
                            'PS': SchedStrategy.PS,
                            'DPS': SchedStrategy.DPS,
                            'GPS': SchedStrategy.GPS,
                            'HOL': SchedStrategy.HOL,
                            'LCFSPR': SchedStrategy.LCFSPR,
                            'EXT': SchedStrategy.EXT,
                        }
                        sched[i] = sched_map.get(s, SchedStrategy.FCFS)
                    else:
                        sched[i] = s
        else:
            sched = {}
    else:
        sched = {}

    _refuse_mixed_priority_chains(sn, sched)
    classprio = _chain_priorities(sn, K)

    # A station with at least as many servers as the closed jobs that can ever reach it never
    # queues, whatever its (single-server-per-job) discipline, so the forward pass treats it
    # as the exact delay it is. The multiserver terms err there: a 6-server FCFS station
    # visited by 4 jobs read R = 1.177 against the exact S = 1.1085, enough to give each
    # layer of an LQN its own chain throughput. Load-, class- and joint-dependent stations
    # keep their own rates and are excluded. Mirrors solver_amvald.m.
    schedfw = dict(sched)
    _exact_delay_sched = (SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFS, SchedStrategy.LCFSPR,
                          SchedStrategy.PS, SchedStrategy.HOL, SchedStrategy.FCFSPRIO, SchedStrategy.FCFSPRPRIO)
    for k in range(M):
        vis = (Vchain[k, :] > 0) & (STchain[k, :] > 0)
        if not np.isfinite(nservers[k]) or not np.any(vis) or np.any(np.isinf(Nchain[vis])) \
                or np.sum(Nchain[vis]) > nservers[k]:
            continue
        if sched.get(k, SchedStrategy.FCFS) not in _exact_delay_sched:
            continue
        has_ld = lldscaling is not None and np.size(lldscaling) > 0 and lldscaling.shape[0] > k \
            and np.any(lldscaling[k, :] != 1)
        has_cd = cdscaling is not None and len(cdscaling) > k and cdscaling[k] is not None
        has_jd = jdscaling is not None and len(jdscaling) > k and jdscaling[k] is not None
        if not has_ld and not has_cd and not has_jd:
            schedfw[k] = SchedStrategy.INF

    # Initialize Q, X, U
    Uchain = np.zeros((M, K))
    Tchain = np.zeros((M, K))

    # Warm-start initialization if a valid hint is available
    Qchain = None
    if getattr(options, 'init_sol', None) is not None:
        init_sol = np.asarray(options.init_sol, dtype=float)
        if init_sol.shape == (M, K):
            Qchain = init_sol.copy()
        # else: stale warm-start hint from a different station/chain basis

    if Qchain is None:
        # Balanced initialization for queue lengths
        Qchain = np.ones((M, K))
        Qchain = Qchain / np.sum(Qchain, axis=0, keepdims=True) * Nchain.reshape(1, -1)
        Qchain[np.isinf(Qchain)] = 0.0
        Qchain[:, Nchain == 0] = 0.0

        # For open classes, zero out at reference station
        for r in range(K):
            if np.isinf(Nchain[r]):
                refstat = int(refstatchain[r, 0]) if refstatchain.ndim > 1 else int(refstatchain[r])
                if refstat < M:
                    Qchain[refstat, r] = 0.0

    nnzclasses = np.where(Nchain > 0)[0]
    # 1/sum(STchain) only where the chain demands any service. A chain whose
    # column is all zero (the never-visited auxiliary chain that the MMT
    # Source->Sink rule leaves behind) gets throughput 0: MATLAB's 1/0 = Inf is
    # replaced by 0 for such an open chain in the loop below, and this port has
    # always zeroed it. Dividing first raised numpy's divide-by-zero warning.
    _st_sum = np.sum(STchain, axis=0)
    Xchain = np.zeros(K)
    np.divide(1.0, _st_sum, out=Xchain, where=_st_sum > 0)

    # For open classes, use arrival rate
    for r in range(K):
        if np.isinf(Nchain[r]):
            refstat = int(refstatchain[r, 0]) if refstatchain.ndim > 1 else int(refstatchain[r])
            if refstat < M and STchain[refstat, r] > 0:
                Xchain[r] = 1.0 / STchain[refstat, r]

    # Initialize utilization
    for k in range(M):
        for r in nnzclasses:
            if np.isinf(nservers[k]):
                Uchain[k, r] = Vchain[k, r] * STchain[k, r] * Xchain[r]
            else:
                Uchain[k, r] = Vchain[k, r] * STchain[k, r] * Xchain[r] / nservers[k]

    # gamma is 3D (K,M,K) for 'lin'/'qdlin' (class-based); 2D (K,M) otherwise.
    if options.method in ('lin', 'qdlin'):
        gamma = np.zeros((K, M, K))  # 3D for class-based corrections
    else:
        gamma = np.zeros((K, M))  # 2D for total corrections
    tau = np.zeros((K, K))

    # Main iteration loop
    omicron = 0.5  # under-relaxation parameter
    totiter = 0
    outer_iter = 0
    max_outer_iter = np.sqrt(options.iter_max)
    # Match MATLAB's max_totiter cap (solver_amvald.m line 3)
    max_totiter = min(options.iter_max, 10000)

    # The Linearizer ('lin'/'qdlin') takes ONE damped sweep per population per
    # outer pass and carries each N-1_s iterate into the next pass, so the outer
    # loop is bounded by the sweep budget alone. Restarting the N-1_s solves from
    # Q*(Nt-1)/Nt and cutting them at sqrt(iter_max) sweeps built gamma from
    # unconverged iterates and made the recursion cycle (2-server PS shared by two
    # classes of 50: X 124.9 -> 87.7 -> 115 -> 124.9 at the default budget), although
    # the Linearizer map itself contracts there (spectral radius 0.225). The other
    # methods keep their nested loops. See _kb/06-solver-catalog.md (MVA section).
    linearizer = options.method in ('lin', 'qdlin')
    block_min = 1 if linearizer else 2
    block_cap = 1 if linearizer else int(np.floor(max_outer_iter)) + 1
    outer_cap = np.inf if linearizer else max_outer_iter
    keep_s = [None] * K  # (Q, X, U) at N-1_s from the previous outer pass
    sub_resid = np.zeros(K)  # residual of the last N-1_s sweep, per class s
    inner_resid = np.inf  # residual of the last population-N sweep

    def _pop_resid(Qpop, Npop, Wpop):
        res = 0.0
        for r in nnzclasses:
            if np.isfinite(Nchain[r]) and float(np.add.reduce(Wpop[:, r])) > 0:
                res = max(res, abs(float(np.add.reduce(Qpop[:, r])) - float(Npop[r])))
        return res

    # Precompute loop-invariant contexts for _solver_amvald_forward_core once per solve.
    _static_ctx = _build_amvald_static_ctx(
        M, K, nservers, lldscaling, cdscaling, jdscaling, schedfw, classprio, options
    )
    _pop_ctx_main = _build_amvald_pop_ctx(K, Nchain, fjauxchain, _static_ctx)
    _pop_ctx_s = {}
    _Nchain_s_map = {}
    if np.isfinite(Nt) and Nt > 0 and linearizer:
        for s in range(K):
            if np.isfinite(Nchain[s]) and Nchain[s] > 0:
                Ns = Nchain.copy()
                Ns[s] = Nchain[s] - 1
                _Nchain_s_map[s] = Ns
                _pop_ctx_s[s] = _build_amvald_pop_ctx(K, Ns, fjauxchain, _static_ctx)

    QchainOuter_1 = Qchain + np.inf
    _log_iters = _console.owns_log()

    # MATLAB: while (outer_iter < 2 || max(max(abs(Qchain-QchainOuter_1))) > tol) && outer_iter < sqrt(options.iter_max) && totiter <= max_totiter
    _console.loop('running the AMVA fixed point (tolerance %g)', tol)
    with np.errstate(over='ignore', invalid='ignore'):
     while (outer_iter < 2 or float(np.abs(Qchain - QchainOuter_1).max()) > tol or float(sub_resid.max()) > tol
            or (linearizer and inner_resid > tol)) \
             and outer_iter < outer_cap and totiter <= max_totiter and not _timeutil.exceeded():
        outer_iter += 1
        QchainOuter_1 = Qchain.copy()
        XchainOuter_1 = Xchain.copy()
        UchainOuter_1 = Uchain.copy()
        # baseline the tau differences below are taken against; None when no recursion runs
        Xchain_ref = XchainOuter_1 if linearizer else None

        # For 'lin'/'qdlin' methods, first iterate at population N-1_s for each class s
        # to compute gamma and tau corrections (MATLAB solver_amvald.m lines 76-142)
        if np.isfinite(Nt) and Nt > 0 and linearizer:
            for s in range(K):
                if s in _Nchain_s_map:  # Don't recur on open/empty classes
                    Nchain_s = _Nchain_s_map[s]
                    pop_ctx_s = _pop_ctx_s[s]
                    Nt_s = Nt - 1

                    if keep_s[s] is not None:
                        # continue from this population's iterate of the previous pass
                        Qchain_s, Xchain_s, Uchain_s = (a.copy() for a in keep_s[s])
                    else:
                        # Initialize at N-1_s by scaling from population N
                        scale = (Nt - 1) / Nt if Nt > 0 else 0.0
                        Qchain_s = Qchain * scale
                        Xchain_s = Xchain * scale
                        Uchain_s = Uchain * scale

                    # Iterate at population N-1_s until convergence
                    iter_s = 0
                    Qchain_s_1 = Qchain_s + np.inf
                    while (iter_s < block_min or float(np.abs(Qchain_s - Qchain_s_1).max()) > tol) and iter_s < block_cap \
                            and not _timeutil.exceeded():
                        iter_s += 1

                        Qchain_s_1 = Qchain_s.copy()
                        Xchain_s_1 = Xchain_s.copy()
                        Uchain_s_1 = Uchain_s.copy()

                        # Forward step at N-1_s
                        Wchain_s, STeff_s = _solver_amvald_forward_core(
                            M, K, nservers, schedparam, lldscaling, cdscaling, jdscaling, schedfw, classprio, gamma, tau,
                            Xchain_ref, Qchain_s_1, Xchain_s_1, Uchain_s_1, STchain, Vchain, Nchain_s, options,
                            fjauxchain, _static_ctx, pop_ctx_s, _relax
                        )

                        totiter += 1
                        if totiter >= max_totiter:
                            break

                        # Update metrics at N-1_s
                        Cchain_s_val = np.zeros(K)
                        for r in nnzclasses:
                            if float(np.add.reduce(Wchain_s[:, r])) == 0:
                                Xchain_s[r] = 0.0
                            else:
                                if math.isinf(float(Nchain_s[r])):
                                    Cchain_s_val[r] = float(np.dot(Vchain[:, r], Wchain_s[:, r]))
                                elif Nchain_s[r] == 0:
                                    Xchain_s[r] = 0.0
                                    Cchain_s_val[r] = 0.0
                                else:
                                    Cchain_s_val[r] = float(np.dot(Vchain[:, r], Wchain_s[:, r]))
                                    # Protect against division by zero/very small values
                                    if Cchain_s_val[r] > 1e-14:
                                        Xchain_s[r] = omicron * Nchain_s[r] / Cchain_s_val[r] + (1 - omicron) * Xchain_s_1[r]
                                    else:
                                        # If C is effectively zero, keep previous X value (no update)
                                        Xchain_s[r] = Xchain_s_1[r]

                            for k in range(M):
                                Qchain_s[k, r] = omicron * Xchain_s[r] * Vchain[k, r] * Wchain_s[k, r] + (1 - omicron) * Qchain_s_1[k, r]
                                Uchain_s[k, r] = omicron * Vchain[k, r] * STeff_s[k, r] * Xchain_s[r] + (1 - omicron) * Uchain_s_1[k, r]
                        sub_resid[s] = max(float(np.abs(Qchain_s - Qchain_s_1).max()),
                                           _pop_resid(Qchain_s, Nchain_s, Wchain_s))
                    keep_s[s] = (Qchain_s.copy(), Xchain_s.copy(), Uchain_s.copy())

                    # Compute gamma and tau from converged N-1_s results
                    if options.method == 'lin':
                        for k in range(M):
                            for r in nnzclasses:
                                if not math.isinf(float(Nchain[r])) and Nchain_s[r] > 0:
                                    gamma[s, k, r] = Qchain_s_1[k, r] / Nchain_s[r] - QchainOuter_1[k, r] / Nchain[r]
                    else:
                        for k in range(M):
                            gval = (float(np.add.reduce(Qchain_s_1[k, :])) / (Nt - 1) - float(np.add.reduce(QchainOuter_1[k, :])) / Nt) if Nt > 1 else 0.0
                            if gamma.ndim == 3:
                                gamma[s, k, 0] = gval
                            else:
                                gamma[s, k] = gval

                    # tau update
                    for r in nnzclasses:
                        tau[s, r] = Xchain_s_1[r] - XchainOuter_1[r]

                    if totiter >= max_totiter:
                        break

            if totiter >= max_totiter:
                break

        # Inner iteration at population N
        inner_iter = 0
        Qchain_1 = Qchain + np.inf

        while (inner_iter < block_min or float(np.abs(Qchain - Qchain_1).max()) > tol) and inner_iter < block_cap \
                and not _timeutil.exceeded():
            inner_iter += 1

            Qchain_1 = Qchain.copy()
            Xchain_1 = Xchain.copy()
            Uchain_1 = Uchain.copy()

            # Forward step
            Wchain, STeff = _solver_amvald_forward_core(
                M, K, nservers, schedparam, lldscaling, cdscaling, jdscaling, schedfw, classprio, gamma, tau,
                Xchain_ref, Qchain_1, Xchain_1, Uchain_1, STchain, Vchain, Nchain, options,
                fjauxchain, _static_ctx, _pop_ctx_main, _relax
            )

            totiter += 1
            if _log_iters:
                _console.iter_line(totiter, 'AMVA sweep %d: queue-length residual %.3e, X = %.6g',
                                   totiter, float(np.abs(Qchain - Qchain_1).max()),
                                   float(np.sum(Xchain[np.isfinite(Xchain)])))
            if totiter >= max_totiter:
                break

            # Update metrics
            Cchain_s = np.zeros(K)
            Rchain = np.zeros((M, K))

            for r in nnzclasses:
                if float(np.add.reduce(Wchain[:, r])) == 0:
                    Xchain[r] = 0.0
                else:
                    if math.isinf(float(Nchain[r])):
                        Cchain_s[r] = float(np.dot(Vchain[:, r], Wchain[:, r]))
                    elif Nchain[r] == 0:
                        Xchain[r] = 0.0
                        Cchain_s[r] = 0.0
                    else:
                        Cchain_s[r] = float(np.dot(Vchain[:, r], Wchain[:, r]))
                        if Cchain_s[r] > 1e-14:
                            Xchain[r] = omicron * Nchain[r] / Cchain_s[r] + (1 - omicron) * Xchain_1[r]
                        else:
                            Xchain[r] = Xchain_1[r]

                for k in range(M):
                    Rchain[k, r] = Vchain[k, r] * Wchain[k, r]
                    Qchain[k, r] = omicron * Xchain[r] * Vchain[k, r] * Wchain[k, r] + (1 - omicron) * Qchain_1[k, r]
                    Tchain[k, r] = Xchain[r] * Vchain[k, r]
                    Uchain[k, r] = omicron * Vchain[k, r] * STeff[k, r] * Xchain[r] + (1 - omicron) * Uchain_1[k, r]
            inner_resid = float(np.abs(Qchain - Qchain_1).max())
            if linearizer:
                inner_resid = max(inner_resid, _pop_resid(Qchain, Nchain, Wchain))

    # Utilization capping (matches solver_amvald.m:200-210): redistribute
    # proportionally by STeff if total utilization exceeds 1.
    for k in range(M):
        sched_k = sched.get(k, SchedStrategy.FCFS)
        if sched_k in [SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.PS, SchedStrategy.LCFSPR, SchedStrategy.DPS, SchedStrategy.HOL]:
            U_sum = np.sum(Uchain[k, :])
            if U_sum > 1:
                for r in range(K):
                    if Vchain[k, r] * STeff[k, r] > 0:
                        # denom = (Vchain(k,:) .* STeff(k,:)) * Xchain(:) - inner product
                        denom = np.sum(Vchain[k, :] * STeff[k, :] * Xchain)
                        if denom > 0:
                            Uchain[k, r] = min(1.0, U_sum) * Vchain[k, r] * STeff[k, r] * Xchain[r] / denom

    # Compute final response times
    Rchain = np.zeros((M, K))
    for k in range(M):
        for r in range(K):
            if Tchain[k, r] > 0:
                Rchain[k, r] = Qchain[k, r] / Tchain[k, r]

    # Clean up non-finite values
    Xchain = np.where(np.isfinite(Xchain), Xchain, 0.0)
    Uchain = np.where(np.isfinite(Uchain), Uchain, 0.0)
    Rchain = np.where(np.isfinite(Rchain), Rchain, 0.0)

    # Zero out results for zero population chains
    for j in range(K):
        if Nchain[j] == 0:
            Xchain[j] = 0.0
            Uchain[:, j] = 0.0
            Qchain[:, j] = 0.0
            Rchain[:, j] = 0.0
            Tchain[:, j] = 0.0

    # Compute cycle times
    C_result = np.sum(Rchain, axis=0).reshape(1, -1)

    # Estimate normalizing constant
    ccl = np.where(np.isfinite(Nchain))[0]
    Nclosed = Nchain[ccl]
    Xclosed = Xchain[ccl]
    valid = Xclosed > options.tol
    if np.any(valid):
        lG = -np.sum(Nclosed[valid] * np.log(Xclosed[valid]))
    else:
        lG = np.nan

    # Residuals, not totiter, decide convergence: the population-N sweep, the outer
    # delta and every N-1_s sweep must all meet tol (solver_amvald.m)
    _amva_converged = bool(inner_resid <= tol and np.max(np.abs(Qchain - QchainOuter_1)) <= tol
                           and np.max(sub_resid) <= tol)
    if _amva_converged:
        _console.step('AMVA converged after %d sweeps, residual %.3e within tolerance %.3e',
                      totiter, float(np.max(np.abs(Qchain - QchainOuter_1))), tol)
    else:
        _console.step('AMVA stopped after %d sweeps with residual %.3e above tolerance %.3e',
                      totiter, float(np.max(np.abs(Qchain - QchainOuter_1))), tol)

    result = AmvaldResult(
        Q=Qchain,
        U=Uchain,
        R=Rchain,
        T=Tchain,
        C=C_result,
        X=Xchain.reshape(1, -1),
        lG=lG,
        totiter=totiter,
        # see _kb/06-solver-catalog.md (MVA: "AMVA convergence flag vs iteration count")
        converged=_amva_converged
    )

    # Saturation rerun (MATLAB solver_amvald.m). In deep saturation a finite
    # FCFS/SIRO/LCFSPR multiserver station under the default/seidmann rule makes
    # the plain iteration cycle (Bk = U^(c-1) is too steep for the 0.5
    # under-relaxation). Such a solve is rerun from the same starting point with
    # the fixed-point-preserving W relaxation of the forward step switched on, and
    # its answer replaces this one only if it converged. A solve that converged
    # here never reaches the rerun, so its answer is unchanged bit for bit. Only
    # the forward step's own stations count (schedfw: a pool that never queues was
    # re-marked INF above).
    # A solve that carries fork-join auxiliary chains (the open classes the MMT
    # transform adds) is NOT rerun: there an unstable auxiliary flow is a
    # divergence, not a cycle, and the relaxation's shrinking steps let the stop
    # test accept it. On lqn_bpmn (LN over MVA) the reruns reported converged
    # layers with QLen up to 1e21 and the whole LN came back non-finite, while
    # the same model without them converges in 92 outer iterations.
    if (not _amva_converged and not _relax
            and not np.any(np.asarray(fjauxchain, dtype=bool))
            and _static_ctx['multiserver_config'] in ('default', 'seidmann')
            and np.any(np.isfinite(Nchain) & (Nchain > 0))):
        relaxable = any(
            np.isfinite(nservers[k]) and nservers[k] > 1
            and schedfw.get(k, SchedStrategy.FCFS) in (SchedStrategy.FCFS, SchedStrategy.SIRO, SchedStrategy.LCFSPR)
            for k in range(M)
        )
        if relaxable and not _timeutil.exceeded():
            _console.step('AMVA did not converge with a saturated multiserver station; '
                          'rerunning with the saturation relaxation')
            damped = solver_amvald(sn, Lchain, STchain, Vchain, alpha, Nchain, SCVchain, refstatchain,
                                   _options_in, _relax=True)
            if damped.converged:
                damped.totiter += totiter
                return damped
            result.totiter = totiter + damped.totiter
    return result


__all__ = [
    'solver_amvald',
    'solver_amvald_forward',
    'solver_amvald_cd_peak_post',
    'solver_amvald_jd_peak_post',
    'AmvaldOptions',
    'AmvaldResult',
    'SchedStrategy',
]

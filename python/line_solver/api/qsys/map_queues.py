"""
MAP and PH Queue Analysis.

Native Python implementations for analyzing queues with Markovian Arrival
Processes (MAP) and Phase-Type (PH) service distributions using BuTools.

Key functions:
    qsys_phph1: PH/PH/1 queue
    qsys_mapph1: MAP/PH/1 queue
    qsys_mapm1: MAP/M/1 queue
    qsys_mapmc: MAP/M/c queue
    qsys_mapmap1: MAP/MAP/1 queue

References:
    Original MATLAB: matlab/src/api/qsys/qsys_*.m
    BuTools library for matrix-analytic queue analysis
"""

import numpy as np
from typing import Dict, Any, Optional, Tuple
from dataclasses import dataclass

from line_solver.api.io.errors import LineInputError


@dataclass
class QueueResult:
    """Result structure for queue analysis."""
    meanQueueLength: float
    meanWaitingTime: float
    meanSojournTime: float
    utilization: float
    queueLengthDist: Optional[np.ndarray] = None
    queueLengthMoments: Optional[np.ndarray] = None
    sojournTimeMoments: Optional[np.ndarray] = None
    analyzer: str = "native"


def ph_to_map(alpha: np.ndarray, T: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Convert a PH distribution to its equivalent MAP representation.

    For a PH renewal process, the MAP has:
        D0 = T (transitions within the PH, no arrival)
        D1 = t * alpha where t = -T*e (exit rates times restart distribution)

    Args:
        alpha: Initial probability vector (1 x n)
        T: Sub-generator matrix (n x n)

    Returns:
        Tuple of (D0, D1):
            D0: MAP hidden transition matrix
            D1: MAP observable transition matrix
    """
    alpha = np.asarray(alpha, dtype=float).flatten()
    T = np.atleast_2d(np.asarray(T, dtype=float))

    n = T.shape[0]

    # D0 = T (hidden transitions)
    D0 = T.copy()

    # Exit rate vector: t = -T * e
    exit_rates = -T @ np.ones(n)

    # D1 = t * alpha (restart to initial distribution)
    D1 = np.outer(exit_rates, alpha)

    return D0, D1


def qsys_phph1(alpha: np.ndarray, T: np.ndarray,
               beta: np.ndarray, S: np.ndarray,
               numQLMoms: int = 3,
               numQLProbs: int = 100,
               numSTMoms: int = 3) -> QueueResult:
    """
    Analyze a PH/PH/1 queue using matrix-analytic methods.

    Converts the arrival PH to MAP representation and uses the
    MMAPPH1FCFS solver from BuTools.

    Args:
        alpha: Arrival PH initial probability vector (1 x n)
        T: Arrival PH generator matrix (n x n)
        beta: Service PH initial probability vector (1 x m)
        S: Service PH generator matrix (m x m)
        numQLMoms: Number of queue length moments to compute (default: 3)
        numQLProbs: Number of queue length probabilities (default: 100)
        numSTMoms: Number of sojourn time moments (default: 3)

    Returns:
        QueueResult with queue performance metrics

    References:
        Original MATLAB: matlab/src/api/qsys/qsys_phph1.m
    """
    alpha = np.asarray(alpha, dtype=float).flatten()
    T = np.atleast_2d(np.asarray(T, dtype=float))
    beta = np.asarray(beta, dtype=float).flatten()
    S = np.atleast_2d(np.asarray(S, dtype=float))

    # Convert arrival PH to MAP
    D0, D1 = ph_to_map(alpha, T)

    # Compute arrival rate
    negTinv = np.linalg.inv(-T)
    mean_interarrival = alpha @ negTinv @ np.ones(T.shape[0])
    lambda_val = 1.0 / mean_interarrival

    # Compute service rate
    negSinv = np.linalg.inv(-S)
    mean_service = beta @ negSinv @ np.ones(S.shape[0])
    mu = 1.0 / mean_service

    rho = lambda_val / mu

    # Check stability
    if rho >= 1:
        return QueueResult(
            meanQueueLength=np.inf,
            meanWaitingTime=np.inf,
            meanSojournTime=np.inf,
            utilization=rho,
            analyzer="native:unstable"
        )

    try:
        # see _kb/03-api-layer.md for rationale
        from line_solver.lib.thirdparty.butools.queues import MMAPPH1FCFS

        D = [np.matrix(D0), np.matrix(D1)]
        ncMoms, ncDistr, stMoms = MMAPPH1FCFS(
            D, [np.matrix(beta)], [np.matrix(S)],
            'ncMoms', numQLMoms, 'ncDistr', numQLProbs, 'stMoms', numSTMoms
        )

        meanQL = ncMoms[0] if len(ncMoms) > 0 else 0.0
        meanST = stMoms[0] if len(stMoms) > 0 else 0.0
        meanWT = max(0, meanST - mean_service)

        return QueueResult(
            meanQueueLength=meanQL,
            meanWaitingTime=meanWT,
            meanSojournTime=meanST,
            utilization=rho,
            queueLengthDist=ncDistr,
            queueLengthMoments=ncMoms,
            sojournTimeMoments=stMoms,
            analyzer="BuTools:MMAPPH1FCFS"
        )

    except ImportError:
        # Fallback to approximation
        # Use M/M/1 approximation with adjusted parameters
        meanQL = rho / (1 - rho)
        meanWT = rho / (lambda_val * (1 - rho))
        meanST = meanWT + mean_service

        return QueueResult(
            meanQueueLength=meanQL,
            meanWaitingTime=meanWT,
            meanSojournTime=meanST,
            utilization=rho,
            analyzer="native:MM1_approx"
        )


def qsys_mapph1(D0: np.ndarray, D1: np.ndarray,
                beta: np.ndarray, S: np.ndarray,
                numQLMoms: int = 3,
                numQLProbs: int = 100,
                numSTMoms: int = 3) -> QueueResult:
    """
    Analyze a MAP/PH/1 queue.

    Args:
        D0: MAP hidden transition matrix
        D1: MAP observable transition matrix
        beta: Service PH initial probability vector
        S: Service PH generator matrix
        numQLMoms: Number of queue length moments
        numQLProbs: Number of queue length probabilities
        numSTMoms: Number of sojourn time moments

    Returns:
        QueueResult with queue performance metrics

    References:
        Original MATLAB: matlab/src/api/qsys/qsys_mapph1.m
    """
    D0 = np.atleast_2d(np.asarray(D0, dtype=float))
    D1 = np.atleast_2d(np.asarray(D1, dtype=float))
    beta = np.asarray(beta, dtype=float).flatten()
    S = np.atleast_2d(np.asarray(S, dtype=float))

    # See qsys_phph1 above: mtfcfs (re-exported by the package, not cfcfs),
    # positional option pairs, np.matrix arguments. As in MATLAB, a missing
    # BUTools is an error, not a fallback.
    from line_solver.lib.thirdparty.butools.queues import MMAPPH1FCFS
    from ..mc import ctmc_solve

    D = [np.matrix(D0), np.matrix(D1)]
    ncMoms, ncDistr, stMoms = MMAPPH1FCFS(
        D, [np.matrix(beta)], [np.matrix(S)],
        'ncMoms', numQLMoms, 'ncDistr', numQLProbs, 'stMoms', numSTMoms
    )

    # Compute utilization from arrival and service rates (MATLAB: ctmc_solve(D0+D1))
    n = D0.shape[0]
    theta = np.asarray(ctmc_solve(D0 + D1), dtype=float).flatten()
    lambda_val = float(theta @ D1 @ np.ones(n))

    negSinv = np.linalg.inv(-S)
    mean_service = beta @ negSinv @ np.ones(S.shape[0])
    mu = 1.0 / mean_service
    rho = lambda_val / mu

    meanQL = ncMoms[0] if len(ncMoms) > 0 else 0.0
    meanST = stMoms[0] if len(stMoms) > 0 else 0.0
    meanWT = max(0, meanST - mean_service)

    return QueueResult(
        meanQueueLength=meanQL,
        meanWaitingTime=meanWT,
        meanSojournTime=meanST,
        utilization=rho,
        queueLengthDist=ncDistr,
        queueLengthMoments=ncMoms,
        sojournTimeMoments=stMoms,
        analyzer="BuTools:MMAPPH1FCFS"
    )


def qsys_mapm1(D0: np.ndarray, D1: np.ndarray,
               mu: float, max_num_comp: int = 500) -> QueueResult:
    """
    Analyze a MAP/M/1 queue using Q-MAM.

    This is a convenience wrapper for qsys_mapmc with c=1 (as in MATLAB).

    Args:
        D0: MAP hidden transition matrix
        D1: MAP observable transition matrix
        mu: Service rate
        max_num_comp: Max number of queue length probabilities (default 500)

    Returns:
        QueueResult with queue performance metrics

    References:
        Original MATLAB: matlab/src/api/qsys/qsys_mapm1.m
    """
    result = qsys_mapmc(D0, D1, mu, 1, max_num_comp)
    result.analyzer = 'Q-MAM:MAP/M/1'
    return result


def qsys_mapmc(D0: np.ndarray, D1: np.ndarray,
               mu: float, c: int, max_num_comp: int = 500) -> QueueResult:
    """
    Analyze a MAP/M/c queue.

    The chain is a level-dependent QBD in the number in system: above level c
    the c servers are all busy, so the blocks repeat as A0 = c*mu*I (down),
    A1 = D0 - c*mu*I (local), A2 = D1 (up) and the tail is matrix-geometric in
    R, solved by cyclic reduction (Q-MAM's default SylvesCR). Below level c the departure rate is level dependent and the boundary
    vector comes from the Gaver, Jacobs and Latouche backward recursion. The
    mean number in system and in queue sum the geometric tail in closed form,
    and the mean waiting time follows from Little's law.

    Args:
        D0: MAP hidden transition matrix
        D1: MAP observable transition matrix
        mu: Service rate per server
        c: Number of servers
        max_num_comp: Cap on the number of queue length probabilities (default 500, as MATLAB)

    Returns:
        QueueResult with queue performance metrics

    Raises:
        LineNumericalValueError: LINE:numerical:Instability when the load is >= 1 (MATLAB and JAR raise too)

    References:
        Perez, Van Velthoven, Van Houdt, Q-MAM, ValueTools 2008 (Q_CT_MAP_M_C)
        Gaver, Jacobs, Latouche, Adv. Appl. Probab. 16:715-731, 1984
        Original MATLAB: matlab/src/api/qsys/qsys_mapmc.m
    """
    from line_solver.lib.thirdparty.qmam import q_ct_map_m_c
    from ..mc import ctmc_solve

    D0 = np.atleast_2d(np.asarray(D0, dtype=float))
    D1 = np.atleast_2d(np.asarray(D1, dtype=float))
    c = int(c)
    res = q_ct_map_m_c(D0, D1, mu, c, max_num_comp=max_num_comp)

    theta = ctmc_solve(D0 + D1)
    lambda_val = float(np.sum(theta @ D1))
    rho = lambda_val / (mu * c)

    # Closed-form means: ql is truncated at max_num_comp and the waiting-time PH stops its
    # Sylvester fixed point on a 1e-10 step, both far off once sp(R) nears 1
    meanQL = res.mean_L
    meanWT = res.mean_Lq / lambda_val
    meanST = meanWT + 1.0 / mu

    return QueueResult(
        meanQueueLength=meanQL,
        meanWaitingTime=meanWT,
        meanSojournTime=meanST,
        utilization=rho,
        queueLengthDist=res.queue_length,
        analyzer="Q-MAM:MAP/M/%d" % c
    )


def qsys_mapmap1(D0_arr: np.ndarray, D1_arr: np.ndarray,
                 D0_srv: np.ndarray, D1_srv: np.ndarray,
                 numQLMoms: int = 3,
                 numQLProbs: int = 100,
                 numSTMoms: int = 3) -> QueueResult:
    """
    Analyze a MAP/MAP/1 FCFS queue using BuTools MAPMAP1.

    Both arrival and service processes are Markovian Arrival Processes.
    MAPMAP1 solves the QBD over (number in system, arrival phase, service
    phase), so the serial correlation of the service MAP is honoured. Until
    2026-11 the service MAP was collapsed to its stationary marginal PH and the
    queue solved as MAP/PH/1, which dropped that correlation.

    Args:
        D0_arr: Arrival MAP hidden transition matrix (C0)
        D1_arr: Arrival MAP observable transition matrix (C1)
        D0_srv: Service MAP hidden transition matrix (D0)
        D1_srv: Service MAP observable transition matrix (D1)
        numQLMoms: Number of queue length moments (default: 3)
        numQLProbs: Number of queue length probabilities (default: 100)
        numSTMoms: Number of sojourn time moments (default: 3)

    Returns:
        QueueResult with queue performance metrics

    References:
        Original MATLAB: matlab/src/api/qsys/qsys_mapmap1.m
    """
    from line_solver.lib.thirdparty.butools.queues import MAPMAP1
    from ..mc import ctmc_solve

    C0 = np.atleast_2d(np.asarray(D0_arr, dtype=float))
    C1 = np.atleast_2d(np.asarray(D1_arr, dtype=float))
    D0_srv = np.atleast_2d(np.asarray(D0_srv, dtype=float))
    D1_srv = np.atleast_2d(np.asarray(D1_srv, dtype=float))

    m = D0_srv.shape[0]
    n = C0.shape[0]

    ncMoms, ncDistr, stMoms = MAPMAP1(
        np.matrix(C0), np.matrix(C1), np.matrix(D0_srv), np.matrix(D1_srv),
        'ncMoms', numQLMoms, 'ncDistr', numQLProbs, 'stMoms', numSTMoms
    )

    # Utilization from arrival and service MAP rates
    thetaArr = np.asarray(ctmc_solve(C0 + C1), dtype=float).flatten()
    thetaSvc = np.asarray(ctmc_solve(D0_srv + D1_srv), dtype=float).flatten()
    lambda_val = float(thetaArr @ C1 @ np.ones(n))
    mu = float(thetaSvc @ D1_srv @ np.ones(m))
    rho = lambda_val / mu

    meanQL = float(ncMoms[0]) if len(ncMoms) > 0 else 0.0
    meanST = float(stMoms[0]) if len(stMoms) > 0 else 0.0

    # Mean service time of the service MAP, 1/mu
    meanWT = max(0, meanST - 1.0 / mu)

    return QueueResult(
        meanQueueLength=meanQL,
        meanWaitingTime=meanWT,
        meanSojournTime=meanST,
        utilization=rho,
        queueLengthDist=ncDistr,
        queueLengthMoments=ncMoms,
        sojournTimeMoments=stMoms,
        analyzer="BuTools:MAPMAP1"
    )


def qsys_mapg1(
    D0: np.ndarray,
    D1: np.ndarray,
    service_moments: np.ndarray,
    num_ql_moms: int = 3,
    num_ql_probs: int = 100,
    num_st_moms: int = 3
) -> QueueResult:
    """
    Analyze a MAP/G/1 queue using BuTools MMAPPH1FCFS.

    The general service time distribution is fitted to a Phase-Type (PH)
    distribution using moment matching before analysis.

    Args:
        D0: MAP hidden transition matrix (n x n)
        D1: MAP arrival transition matrix (n x n)
        service_moments: First k raw moments of service time [E[S], E[S^2], ...]
                        (k = 2 or 3 for best accuracy)
        num_ql_moms: Number of queue length moments to compute (default: 3)
        num_ql_probs: Number of queue length probabilities (default: 100)
        num_st_moms: Number of sojourn time moments to compute (default: 3)

    Returns:
        QueueResult with queue performance metrics

    References:
        Original MATLAB: matlab/src/api/qsys/qsys_mapg1.m

    Note:
        Uses the MMAPPH1FCFS solver from BuTools after fitting the general
        service distribution to a PH distribution.
    """
    D0 = np.atleast_2d(np.asarray(D0, dtype=float))
    D1 = np.atleast_2d(np.asarray(D1, dtype=float))
    service_moments = np.asarray(service_moments, dtype=float).flatten()

    from line_solver.lib.thirdparty.butools.queues import MMAPPH1FCFS
    from ..mc import ctmc_solve

    # Admissibility of the moments, and the deterministic case (MATLAB
    # qsys_mapg1.m): cv2 within _MAPG1_DET_TOL of zero is deterministic service
    # and goes to qsys_mapd1; cv2 < 0 or m1*m3 < m2^2 is LINE:input:Argument.
    m1 = float(service_moments[0])
    if len(service_moments) >= 2:
        m2 = float(service_moments[1])
        cv2 = m2 / (m1 * m1) - 1.0
        if cv2 < -_MAPG1_DET_TOL:
            raise LineInputError(
                'qsys_mapg1: the second service moment %g is below m1^2 = %g (cv2 = %g < 0): '
                'no distribution has these moments' % (m2, m1 * m1, cv2),
                error_id='LINE:input:Argument')
        is_det = abs(cv2) <= _MAPG1_DET_TOL
        if len(service_moments) >= 3:
            m3 = float(service_moments[2])
            if is_det:
                if abs(m3 / m1 ** 3 - 1.0) > _MAPG1_DET_TOL:
                    raise LineInputError(
                        'qsys_mapg1: m2 = m1^2 makes the service deterministic, so m3 must be '
                        'm1^3 = %g, not %g' % (m1 ** 3, m3),
                        error_id='LINE:input:Argument')
            elif m1 * m3 - m2 * m2 < -_MAPG1_DET_TOL * m2 * m2:
                raise LineInputError(
                    'qsys_mapg1: the third service moment %g is below m2^2/m1 = %g: no '
                    'distribution on [0, inf) has these moments' % (m3, m2 * m2 / m1),
                    error_id='LINE:input:Argument')
        if is_det:
            return _mapg1_deterministic(D0, D1, m1, num_ql_moms, num_ql_probs, num_st_moms)

    # Fit service distribution to PH using moment matching
    sigma, S = _fit_service_to_ph(service_moments)

    # Build arrival MMAP structure for BuTools (single class)
    D = [np.matrix(D0), np.matrix(D1)]

    # Service parameters as cell arrays
    sigma_list = [np.matrix(np.asarray(sigma, dtype=float).reshape(1, -1))]
    S_list = [np.matrix(np.atleast_2d(np.asarray(S, dtype=float)))]

    # Call BuTools solver (as in MATLAB, any failure propagates to the caller)
    nc_moms, nc_distr, st_moms = MMAPPH1FCFS(
        D, sigma_list, S_list,
        'ncMoms', num_ql_moms,
        'ncDistr', num_ql_probs,
        'stMoms', num_st_moms
    )

    # Compute utilization from arrival and service rates. Every branch of
    # _fit_service_to_ph preserves m1 (APHFrom3Moments clamps m2 and m3 only),
    # so the input mean is the fitted law's mean.
    theta = np.asarray(ctmc_solve(D0 + D1), dtype=float).flatten()
    lambda_val = float(theta @ D1 @ np.ones(D0.shape[0]))
    mean_service = service_moments[0]
    rho = lambda_val * mean_service

    # Extract results
    mean_ql = nc_moms[0] if len(nc_moms) > 0 else 0
    mean_st = st_moms[0] if len(st_moms) > 0 else 0
    mean_wt = max(0, mean_st - mean_service)

    return QueueResult(
        meanQueueLength=mean_ql,
        meanWaitingTime=mean_wt,
        meanSojournTime=mean_st,
        utilization=rho,
        queueLengthDist=np.array(nc_distr) if nc_distr is not None else None,
        queueLengthMoments=np.array(nc_moms) if nc_moms is not None else None,
        sojournTimeMoments=np.array(st_moms) if st_moms is not None else None,
        analyzer="BuTools:MMAPPH1FCFS"
    )


# cv2 is scale-free; [m1, m1^2] written in floating point leaves it a few ulps
# off zero (e.g. [0.1, 0.01] gives cv2 = -2.2e-16), so "cv2 = 0" is a tolerance.
_MAPG1_DET_TOL = 1e-12


def _mapg1_deterministic(D0, D1, s, num_ql_moms, num_ql_probs, num_st_moms) -> QueueResult:
    """The cv2 = 0 case of qsys_mapg1: qsys_mapd1 in qsys_mapg1's layout.

    Queue-length moments are those of the whole distribution qsys_mapd1
    returns; queueLengthDist keeps its first num_ql_probs entries (zero-padded);
    sojournTimeMoments has length num_st_moms, the exact mean followed by NaN,
    as MAP/D/1 has no closed form for the higher sojourn moments under a
    non-Poisson arrival (MATLAB mapg1Deterministic).
    """
    from .mapdc import qsys_mapd1
    r = qsys_mapd1(D0, D1, s)
    ql = np.asarray(r['queue_length_dist'], dtype=float).flatten()
    n = np.arange(len(ql), dtype=float)
    ql_moms = np.array([float(np.sum(n ** k * ql)) for k in range(1, num_ql_moms + 1)])
    dist = np.zeros(num_ql_probs)
    m = min(num_ql_probs, len(ql))
    dist[:m] = ql[:m]
    if num_st_moms >= 1:
        st_moms = np.full(num_st_moms, np.nan)
        st_moms[0] = r['mean_sojourn_time']
    else:
        st_moms = np.array([])
    return QueueResult(
        meanQueueLength=r['mean_queue_length'],
        meanWaitingTime=r['mean_waiting_time'],
        meanSojournTime=r['mean_sojourn_time'],
        utilization=r['utilization'],
        queueLengthDist=dist,
        queueLengthMoments=ql_moms,
        sojournTimeMoments=st_moms,
        analyzer=r['analyzer']
    )


def _fit_service_to_ph(moments: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Fit a general service time distribution to a PH distribution.

    Uses moment matching with APHFrom3Moments when 3 moments are available
    (falling back to PH2From3Moments, then exponential), otherwise simpler
    two-moment approximations (MATLAB fitServiceToPH in qsys_mapg1.m).

    Args:
        moments: Raw moments [E[S], E[S^2], ...] (at least mean required)

    Returns:
        Tuple of (sigma, S) where sigma is initial distribution and S is generator
    """
    m1 = moments[0]

    if len(moments) >= 3:
        # Use APH from 3 moments for best accuracy
        try:
            from line_solver.lib.thirdparty.butools.ph import APHFrom3Moments
            sigma, S = APHFrom3Moments(list(moments[:3]))
            return np.asarray(sigma, dtype=float).flatten(), np.atleast_2d(np.asarray(S, dtype=float))
        except Exception:  # noqa: BLE001 - butools raises bare Exception on infeasible moments
            # Fallback to 2-phase PH
            try:
                from line_solver.lib.thirdparty.butools.ph import PH2From3Moments
                sigma, S = PH2From3Moments(list(moments[:3]))
                return np.asarray(sigma, dtype=float).flatten(), np.atleast_2d(np.asarray(S, dtype=float))
            except Exception:  # noqa: BLE001 - butools raises bare Exception on infeasible moments
                # Ultimate fallback to exponential
                return _create_exponential_ph(m1)
    elif len(moments) >= 2:
        # Use 2 moments - create PH(2) with matching mean and variance
        m2 = moments[1]
        cv2 = m2 / (m1 * m1) - 1.0  # Squared coefficient of variation

        # cv2 <= 0 never reaches here: qsys_mapg1 refuses cv2 < 0 and sends
        # cv2 = 0 to qsys_mapd1
        if cv2 < 1:
            # Hypoexponential: moment-exact Tijms Erlang mixture (a rounded
            # Erlang-k matched only the mean)
            return _create_erlang_mixture_ph(m1, cv2)
        elif cv2 == 1:
            # Exponential
            return _create_exponential_ph(m1)
        else:
            # Hyperexponential: use 2-phase hyperexponential
            return _create_hyperexp2_ph(m1, cv2)
    else:
        # Only mean provided - use exponential
        return _create_exponential_ph(m1)


def _create_exponential_ph(mean: float) -> Tuple[np.ndarray, np.ndarray]:
    """Create an exponential PH distribution."""
    sigma = np.array([1.0])
    S = np.array([[-1.0 / mean]])
    return sigma, S


def _create_erlang_mixture_ph(mean: float, cv2: float) -> Tuple[np.ndarray, np.ndarray]:
    """Moment-exact PH for 0 < cv2 < 1 (Tijms 2003, Sec. 2.4).

    With k = ceil(1/cv2): Erlang(k-1, a) with probability p and Erlang(k, a)
    otherwise, p = (k cv2 - sqrt(k(1+cv2) - k^2 cv2)) / (1+cv2) and
    a = (k-p)/mean. As a PH on k phases in series a job enters phase 2 with
    probability p. Same fit as MATLAB createErlangMixturePH.
    """
    k = int(np.ceil(1.0 / cv2))
    p = (k * cv2 - np.sqrt(k * (1.0 + cv2) - k * k * cv2)) / (1.0 + cv2)
    p = min(max(float(p), 0.0), 1.0)
    a = (k - p) / mean
    sigma = np.zeros(k)
    sigma[0] = 1.0 - p
    sigma[1] = p
    S = np.zeros((k, k))
    for i in range(k):
        S[i, i] = -a
        if i < k - 1:
            S[i, i + 1] = a
    return sigma, S


def _create_hyperexp2_ph(mean: float, cv2: float) -> Tuple[np.ndarray, np.ndarray]:
    """Create a 2-phase hyperexponential with matched mean and cv2."""
    # Balanced means approach
    p = 0.5 * (1.0 + np.sqrt((cv2 - 1.0) / (cv2 + 1.0)))
    lambda1 = 2.0 * p / mean
    lambda2 = 2.0 * (1.0 - p) / mean

    sigma = np.array([p, 1.0 - p])
    S = np.diag([-lambda1, -lambda2])

    return sigma, S


__all__ = [
    'QueueResult',
    'ph_to_map',
    'qsys_phph1',
    'qsys_mapph1',
    'qsys_mapm1',
    'qsys_mapmc',
    'qsys_mapmap1',
    'qsys_mapg1',
]

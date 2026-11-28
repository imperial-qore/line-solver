"""
M/G/1 variants with exact mean-value closed forms.

Native Python ports of MATLAB:
    qsys_mxg1          - M^X/G/1 FCFS with batch Poisson arrivals
    qsys_mg1_vacation  - M/G/1 and M^X/G/1 exhaustive service with multiple or
                         single server vacations
    qsys_mg1_breakdown - M/G/1 FCFS with a server that fails (exponential up
                         time, busy or idle) and is repaired (general repair),
                         the semantics of Queue.setBreakdown with no down service

Each returns (W, Wq, U, Q), as the MATLAB functions do.

References:
    B. R. Haverkort, Performance of Computer Communication Systems: A
    Model-Based Approach, Wiley, 1998, Sections 5.4 and 5.5.
    D. P. Gaver, A waiting line with interrupted service, including priorities,
    J. Royal Statistical Society B 24(1), 1962.
    B. Avi-Itzhak and P. Naor, Some queuing problems with the service station
    subject to breakdown, Operations Research 11(3), 1963.
    P. D. Welch, On a generalized M/G/1 queuing process in which the first
    customer of each busy period receives exceptional service, Operations
    Research 12(5), 1964.
"""

import math
from typing import Optional, Tuple

import numpy as np

from line_solver.api.io.errors import LineInputError, LineNumericalError, LineUnsupportedError

_ARG = 'LINE:input:Argument'


def _is_distribution(x) -> bool:
    return hasattr(x, 'getMean') and hasattr(x, 'evalLST')


def _two_moments(dist) -> Tuple[float, float]:
    m = float(dist.getMean())
    return m, float(dist.getVar()) + m * m


def qsys_mxg1(lambda_batch: float, mu: float, cs: float,
              E_X_or_batch_sizes, E_X2_or_pmf,
              mode: Optional[str] = None) -> Tuple[float, float, float, float]:
    """M^X/G/1 FCFS queue with batch Poisson arrivals (MATLAB qsys_mxg1.m).

    Batch-size input forms (as qsys_mxm1):
        qsys_mxg1(lambda_batch, mu, cs, E_X, E_X2)
        qsys_mxg1(lambda_batch, mu, cs, batch_sizes, pmf)
        qsys_mxg1(lambda_batch, mu, cs, E_X, Var_X, 'variance')

    With E[S] = 1/mu and E[S^2] = (1+cs^2)/mu^2 (Haverkort 1998, eq. 5.31):
        Wq = lambda E[S^2]/(2(1-rho)) + E[X(X-1)] E[S]/(2 E[X] (1-rho))

    Returns (W, Wq, U, Q): arbitrary-job response time, waiting time,
    utilization rho = lambda_batch E[X]/mu and mean number in system.
    """
    if mode is not None and str(mode).lower() == 'variance':
        E_X = float(E_X_or_batch_sizes)
        E_X2 = float(E_X2_or_pmf) + E_X ** 2
    elif hasattr(E_X_or_batch_sizes, '__len__') and np.asarray(E_X_or_batch_sizes).size > 1:
        sizes = np.asarray(E_X_or_batch_sizes, dtype=float).flatten()
        pmf = np.asarray(E_X2_or_pmf, dtype=float).flatten()
        if sizes.size != pmf.size:
            raise LineInputError('Batch sizes and PMF must have the same length', error_id=_ARG)
        if np.any(pmf < 0) or not np.sum(pmf) > 0:
            raise LineInputError('The batch-size PMF must be nonnegative with a positive sum', error_id=_ARG)
        pmf = pmf / np.sum(pmf)
        E_X = float(np.sum(sizes * pmf))
        E_X2 = float(np.sum(sizes ** 2 * pmf))
    else:
        E_X = float(E_X_or_batch_sizes)
        E_X2 = float(E_X2_or_pmf)

    lambda_batch = float(lambda_batch)
    mu = float(mu)
    cs = float(cs)
    if not (lambda_batch > 0) or not (mu > 0) or not (cs >= 0) or not math.isfinite(mu):
        raise LineInputError('qsys_mxg1 needs lambda_batch > 0, 0 < mu < Inf and cs >= 0', error_id=_ARG)
    if not (E_X >= 1) or not (E_X2 >= E_X ** 2 * (1 - 1e-12)):
        raise LineInputError('qsys_mxg1 needs a batch size of mean >= 1 with E[X^2] >= E[X]^2', error_id=_ARG)

    ES = 1.0 / mu
    ES2 = (1.0 + cs ** 2) / mu ** 2
    lam = lambda_batch * E_X
    rho = lam * ES
    if rho >= 1:
        raise LineNumericalError(f'System is unstable: rho = {rho:.6f} >= 1',
                                 error_id='LINE:numerical:Instability')
    Wq = lam * ES2 / (2 * (1 - rho)) + (E_X2 - E_X) * ES / (2 * E_X * (1 - rho))
    W = Wq + ES
    return W, Wq, rho, lam * W


def qsys_mg1_vacation(lambda_: float, mu: float, cs: float, EV, EV2=None,
                      policy: str = 'multiple', lst=None,
                      E_X: float = 1.0, E_X2: float = 1.0) -> Tuple[float, float, float, float]:
    """M/G/1 (and M^X/G/1) exhaustive service with server vacations
    (MATLAB qsys_mg1_vacation.m).

        qsys_mg1_vacation(lambda_, mu, cs, EV, EV2)
        qsys_mg1_vacation(lambda_, mu, cs, Vdist)
        qsys_mg1_vacation(..., policy='single', lst=V*(lambda_))
        qsys_mg1_vacation(..., E_X=E_X, E_X2=E_X2)

    'multiple' (Haverkort 1998, eq. 5.38, 5.41): Wq = E[V^2]/(2E[V]) + Wq(M^X/G/1)
    'single'   (Haverkort 1998, eq. 5.39):
        Wq = lambda E[V^2]/(2 (V*(lambda) + lambda E[V])) + Wq(M^X/G/1)
    lambda_ is the batch rate when E_X, E_X2 describe a batch size. ``lst`` is
    a number or a callable of s; with a Distribution EV it defaults to
    EV.evalLST(lambda_).

    Returns (W, Wq, U, Q) with U = lambda_ E_X / mu and Q = lambda_ E_X W.
    """
    vdist = None
    if _is_distribution(EV):
        if EV2 is not None:
            raise LineInputError('a vacation Distribution replaces EV and EV2; do not give EV2', error_id=_ARG)
        vdist = EV
        EV, EV2 = _two_moments(vdist)
    elif EV2 is None:
        raise LineInputError('qsys_mg1_vacation needs the second moment EV2 of the vacation time after EV, '
                             'or a vacation Distribution in place of EV', error_id=_ARG)
    EV = float(EV)
    EV2 = float(EV2)
    if not (EV > 0) or not math.isfinite(EV) or not (EV2 >= EV ** 2 * (1 - 1e-12)) or not math.isfinite(EV2):
        raise LineInputError('qsys_mg1_vacation needs a vacation with 0 < E[V] < Inf and '
                             'E[V]^2 <= E[V^2] < Inf', error_id=_ARG)

    _, Wq_base, _, _ = qsys_mxg1(lambda_, mu, cs, E_X, E_X2)

    pol = str(policy).lower()
    if pol == 'multiple':
        Wvac = EV2 / (2 * EV)
    elif pol == 'single':
        if lst is None:
            if vdist is None:
                raise LineInputError('the single-vacation policy needs the vacation LST at the arrival rate, '
                                     "V*(lambda) = E[exp(-lambda V)]: pass 'lst', or the vacation as a "
                                     'Distribution', error_id=_ARG)
            vlst = float(vdist.evalLST(lambda_))
        elif callable(lst):
            vlst = float(lst(lambda_))
        else:
            vlst = float(lst)
        if not (0 <= vlst < 1):
            raise LineInputError('the vacation LST at lambda must lie in [0,1) for a vacation with E[V] > 0',
                                 error_id=_ARG)
        Wvac = lambda_ * EV2 / (2 * (vlst + lambda_ * EV))
    else:
        raise LineInputError(f"unknown vacation policy '{policy}'; use 'multiple' or 'single'", error_id=_ARG)

    Wq = Wq_base + Wvac
    W = Wq + 1.0 / mu
    return W, Wq, lambda_ * E_X / mu, lambda_ * E_X * W


def qsys_mg1_breakdown(lambda_: float, mu: float, cs: float, alpha, ER, ER2=None,
                       RLST=None) -> Tuple[float, float, float, float]:
    """M/G/1 FCFS queue whose server breaks down and is repaired
    (MATLAB qsys_mg1_breakdown.m).

        qsys_mg1_breakdown(lambda_, mu, cs, alpha, ER, ER2, RLST)
        qsys_mg1_breakdown(lambda_, mu, cs, alpha, Rdist)
        qsys_mg1_breakdown(lambda_, mu, cs, Fdist, ...)    # Fdist an Exp

    An up server fails after an exponential time of rate alpha whether busy or
    idle; repair R is general; arrivals continue while down and an interrupted
    job resumes (preemptive resume). With p = alpha/(lambda+alpha) and
    r = R*(lambda), the residual repair D met by a job arriving to an empty
    system has
        E[D]   = p (E[R] - (1-r)/lambda) / (1 - p r)
        E[D^2] = p (E[R^2] - 2E[R]/lambda + 2(1-r)/lambda^2) / (1 - p r)
    and each job holds the server for C = S + repairs during S (Gaver 1962):
        E[C] = E[S](1 + alpha E[R]),  E[C^2] = E[S^2](1 + alpha E[R])^2 + alpha E[S] E[R^2].
    The queue is an M/G/1 with exceptional first service C0 = D + C (Welch 1964).

    Returns (W, Wq, U, Q): W = E[N]/lambda, Wq = W - 1/mu, U = lambda/mu, Q = E[N].
    """
    if _is_distribution(alpha):
        if type(alpha).__name__ != 'Exp':
            raise LineUnsupportedError('the closed form needs an exponential failure time: a non-exponential '
                                       'up time makes the server status at an idle arrival depend on its age',
                                       error_id='LINE:unsupported:NonExponential')
        alpha = float(alpha.getRate())
    if _is_distribution(ER):
        if ER2 is not None or RLST is not None:
            raise LineInputError('a repair Distribution replaces ER, ER2 and RLST; give no further arguments',
                                 error_id=_ARG)
        rdist = ER
        ER, ER2 = _two_moments(rdist)
        rlst = float(rdist.evalLST(lambda_))
    else:
        if ER2 is None or RLST is None:
            raise LineInputError('qsys_mg1_breakdown needs ER, ER2 and RLST = R*(lambda), the repair LST at the '
                                 'arrival rate (failures also strike an idle server), or a repair Distribution '
                                 'in place of ER', error_id=_ARG)
        rlst = float(RLST(lambda_)) if callable(RLST) else float(RLST)

    lam = float(lambda_)
    mu = float(mu)
    cs = float(cs)
    alpha = float(alpha)
    ER = float(ER)
    ER2 = float(ER2)
    if not (lam > 0) or not (mu > 0) or not math.isfinite(mu) or not (cs >= 0):
        raise LineInputError('qsys_mg1_breakdown needs lambda > 0, 0 < mu < Inf and cs >= 0', error_id=_ARG)
    if not (alpha >= 0) or not math.isfinite(alpha):
        raise LineInputError('qsys_mg1_breakdown needs a finite failure rate alpha >= 0', error_id=_ARG)
    if not (ER > 0) or not math.isfinite(ER) or not (ER2 >= ER ** 2 * (1 - 1e-12)) or not math.isfinite(ER2):
        raise LineInputError('qsys_mg1_breakdown needs a repair time with 0 < E[R] < Inf and '
                             'E[R]^2 <= E[R^2] < Inf', error_id=_ARG)
    if not (0 < rlst < 1):
        raise LineInputError('the repair LST at lambda, R*(lambda), must lie in (0,1)', error_id=_ARG)

    ES = 1.0 / mu
    ES2 = (1.0 + cs ** 2) / mu ** 2
    avail = 1.0 + alpha * ER
    EC = ES * avail
    EC2 = ES2 * avail ** 2 + alpha * ES * ER2
    a = lam * EC
    if a >= 1:
        raise LineNumericalError(f'System is unstable: lambda E[S] (1 + alpha E[R]) = {a:.6f} >= 1',
                                 error_id='LINE:numerical:Instability')
    p = alpha / (lam + alpha)
    ED = p * (ER - (1 - rlst) / lam) / (1 - p * rlst)
    ED2 = p * (ER2 - 2 * ER / lam + 2 * (1 - rlst) / lam ** 2) / (1 - p * rlst)
    EC0 = ED + EC
    EC02 = ED2 + 2 * ED * EC + EC2
    a0 = lam * EC0
    a2 = lam ** 2 * EC2
    a02 = lam ** 2 * EC02
    Q = ((2 * a0 + a02) * (1 - a) + a0 * a2) / (2 * (1 - a) * (1 - a + a0))
    W = Q / lam
    return W, W - ES, lam * ES, Q


__all__ = [
    'qsys_mxg1',
    'qsys_mg1_vacation',
    'qsys_mg1_breakdown',
]

"""
Basic single-queue system analysis algorithms.

Native Python implementations for M/M/1, M/M/k, M/G/1, G/M/1, and M/G/inf queues.
"""

import numpy as np
from typing import Dict, Optional, Any


def _erlang_c(k: int, rho: float) -> float:
    """
    Erlang-C formula (probability all servers busy).

    Args:
        k: Number of servers
        rho: Utilization per server (lambda / (k * mu))

    Returns:
        Probability that an arriving customer must wait
    """
    if rho >= 1.0:
        return 1.0

    # Erlang B recursion B_j = A B_{j-1}/(j + A B_{j-1}), A = k*rho, then
    # C = B/(1 - rho(1-B)). The running terms (k*rho)^j/j! overflow once k*rho
    # exceeds about 700; the recursion never forms them.
    B = _erlang_b(k, k * rho)
    return B / (1 - rho * (1 - B))


def _erlang_b(k: int, a: float) -> float:
    """
    Erlang-B formula (blocking probability for M/M/k/k).

    Args:
        k: Number of servers (and capacity)
        a: Offered load (lambda / mu)

    Returns:
        Blocking probability
    """
    # Recursive formula: B(k,a) = a*B(k-1,a) / (k + a*B(k-1,a))
    B = 1.0
    for i in range(1, k + 1):
        B = a * B / (i + a * B)
    return B

def qsys_mm1(lambda_val: float, mu: float, tPoints=None, percentiles=None,
             nmax=None, return_res: bool = False) -> Dict[str, float]:
    """
    Analyze M/M/1 queue (Poisson arrivals, exponential service).

    Args:
        lambda_val: Arrival rate (lambda)
        mu: Service rate
        tPoints, percentiles, nmax: options of the MATLAB ``res`` output
            (waiting/sojourn CDFs and busy-period pdf at tPoints, sojourn and
            waiting percentiles in percent, queue-length truncation).
        return_res: also merge the MATLAB ``res`` fields (meanQueueLength,
            varQueueLength, ..., queueLengthDist, meanBusyPeriod, analyzer)
            into the returned dict; implied by any option. Raises
            LINE:input:Unstable when rho >= 1, as MATLAB does with nargout > 2.

    Returns:
        dict: Performance measures including:
            - L: Mean number in system
            - Lq: Mean number in queue
            - W: Mean response time (time in system)
            - Wq: Mean waiting time (time in queue)
            - rho: Utilization (lambda/mu)

    Example:
        >>> result = qsys_mm1(0.5, 1.0)
        >>> print(f"Utilization: {result['rho']:.2f}")
        Utilization: 0.50
    """
    rho = lambda_val / mu
    want_res = return_res or tPoints is not None or percentiles is not None or nmax is not None

    if rho >= 1.0:
        if want_res:
            from line_solver.api.io.logging import line_error
            line_error('qsys_mm1', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
        # saturated: no steady state, the mean response time is unbounded
        return {
            'L': np.inf,
            'Lq': np.inf,
            'W': np.inf,
            'Wq': np.inf,
            'rho': rho
        }

    # Little's law and M/M/1 formulas
    L = rho / (1 - rho)
    Lq = rho**2 / (1 - rho)
    W = 1 / (mu - lambda_val)  # = L / lambda
    Wq = rho / (mu - lambda_val)  # = Lq / lambda

    out = {
        'L': L,
        'Lq': Lq,
        'W': W,
        'Wq': Wq,
        'rho': rho
    }
    if want_res:
        out.update(_mm1_res(lambda_val, mu, rho, tPoints, percentiles, nmax))
    return out


def _mm1_res(lambda_val, mu, rho, tPoints, pct, nmax):
    """MATLAB qsys_mm1 ``res`` struct (stable case)."""
    from scipy.special import ive
    from ._exact_helpers import as_row
    ET = 1.0 / (mu * (1 - rho))
    res = {
        'meanQueueLength': rho / (1 - rho),
        'varQueueLength': rho / (1 - rho) ** 2,
        'meanQueueLengthQ': rho ** 2 / (1 - rho),
        'varQueueLengthQ': rho ** 2 * (1 + rho - rho ** 2) / (1 - rho) ** 2,
        'meanWaitingTime': rho * ET,
        'varWaitingTime': rho * (2 - rho) / (mu ** 2 * (1 - rho) ** 2),
        'meanSojournTime': ET,
        'varSojournTime': ET ** 2,
        'probWait': rho,
        'condMeanWaitingTime': ET,
        'throughput': lambda_val,
        'utilization': rho,
    }
    if nmax is None:
        nmax = max(1, int(np.ceil(np.log(1e-14) / np.log(rho))))
    res['queueLengthDist'] = (1 - rho) * rho ** np.arange(int(nmax) + 1)
    res['meanBusyPeriod'] = (1.0 / mu) / (1 - rho)
    res['varBusyPeriod'] = (1 + rho) / (mu ** 2 * (1 - rho) ** 3)
    res['meanIdlePeriod'] = 1.0 / lambda_val
    tPoints = as_row(tPoints)
    pct = as_row(pct)
    if tPoints is not None:
        t = np.maximum(tPoints, 0.0)
        res['tPoints'] = tPoints
        res['waitingTimeCdf'] = (tPoints >= 0) * (1 - rho * np.exp(-t / ET))
        res['sojournTimeCdf'] = (tPoints >= 0) * (1 - np.exp(-t / ET))
        x = 2 * t * np.sqrt(lambda_val * mu)
        with np.errstate(divide='ignore', invalid='ignore'):
            f = np.sqrt(mu / lambda_val) / t * ive(1, x) * np.exp(x - (lambda_val + mu) * t)
        f[t == 0] = mu  # lim_{t->0} f(t) = mu
        f[tPoints < 0] = 0
        res['busyPeriodPdf'] = f
    if pct is not None:
        res['percentiles'] = pct
        res['sojournTimePercentile'] = ET * np.log(100.0 / (100 - pct))
        res['waitingTimePercentile'] = np.maximum(0, ET * np.log(100 * rho / (100 - pct)))
    res['analyzer'] = 'exact:M/M/1'
    return res

def qsys_mmk(lambda_val: float, mu: float, k: int, tPoints=None, percentiles=None,
             nmax=None, return_res: bool = False) -> Dict[str, float]:
    """
    Analyze M/M/k queue (Poisson arrivals, k exponential servers).

    Args:
        lambda_val: Arrival rate (lambda)
        mu: Service rate per server
        k: Number of parallel servers
        tPoints, percentiles, nmax: options of the MATLAB ``res`` output.
        return_res: also merge the MATLAB ``res`` fields (Erlang-C based
            moments, queueLengthDist, CDFs/percentiles, analyzer) into the
            returned dict; implied by any option. Raises LINE:input:Unstable
            when rho >= 1, as MATLAB does with nargout > 2.

    Returns:
        dict: Performance measures including:
            - L: Mean number in system
            - Lq: Mean number in queue
            - W: Mean response time
            - Wq: Mean waiting time
            - rho: Utilization per server (lambda/(k*mu))
            - P0: Probability of empty system

    Example:
        >>> result = qsys_mmk(2.0, 1.0, 3)
        >>> print(f"Utilization: {result['rho']:.2f}")
        Utilization: 0.67
    """
    rho = lambda_val / (mu * k)
    a = lambda_val / mu  # Offered load
    want_res = return_res or tPoints is not None or percentiles is not None or nmax is not None

    if rho >= 1.0:
        if want_res:
            from line_solver.api.io.logging import line_error
            line_error('qsys_mmk', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
        # saturated: no steady state, the mean response time is unbounded
        return {
            'L': np.inf,
            'Lq': np.inf,
            'W': np.inf,
            'Wq': np.inf,
            'rho': rho,
            'P0': 0.0
        }

    # Erlang-C formula
    C = _erlang_c(k, rho)

    # Queue length in queue
    Lq = C * rho / (1 - rho)

    # Total in system
    L = Lq + a

    # Waiting times via Little's law
    Wq = Lq / lambda_val
    W = L / lambda_val

    # P0: probability of empty system
    # Sum of (k*rho)^j/j! for j=0 to k-1, plus (k*rho)^k/(k!(1-rho))
    kr = k * rho
    sum_term = 0.0
    term = 1.0
    sum_term += term
    for j in range(1, k):
        term *= kr / j
        sum_term += term
    term *= kr / k  # Now term = (k*rho)^k / k!
    sum_term += term / (1 - rho)
    P0 = 1.0 / sum_term

    out = {
        'L': L,
        'Lq': Lq,
        'W': W,
        'Wq': Wq,
        'rho': rho,
        'P0': P0
    }
    if want_res:
        out.update(_mmk_res(lambda_val, mu, int(k), rho, tPoints, percentiles, nmax))
    return out


def _mmk_res(lambda_val, mu, k, rho, tPoints, pct, nmax):
    """MATLAB qsys_mmk ``res`` struct (stable case)."""
    from scipy.special import gammaln
    from ._exact_helpers import as_row, ccdf_inverse, exp2_sojourn_ccdf
    A = lambda_val / mu
    a = rho
    B = 1.0
    for j in range(1, k + 1):
        B = A * B / (j + A * B)
    C = k * B / (k - A * (1 - B))
    theta = k * mu * (1 - a)
    EQ = C * a / (1 - a)
    VQ = a * C * (1 + a - a * C) / (1 - a) ** 2
    EW = C / theta
    VW = C * (2 - C) / theta ** 2
    res = {
        'meanQueueLength': EQ + A,
        'varQueueLength': VQ + A * (1 + C),
        'meanQueueLengthQ': EQ,
        'varQueueLengthQ': VQ,
        'meanWaitingTime': EW,
        'varWaitingTime': VW,
        'meanSojournTime': EW + 1 / mu,
        'varSojournTime': VW + 1 / mu ** 2,
        'probWait': C,
        'condMeanWaitingTime': 1 / theta,
        'throughput': lambda_val,
        'utilization': a,
    }
    if nmax is None:
        nmax = k + max(1, int(np.ceil(np.log(1e-14 * (1 - a)) / np.log(a))))
    n = np.arange(int(nmax) + 1)
    logp = n * np.log(A) - gammaln(np.minimum(n, k) + 1) - np.maximum(n - k, 0) * np.log(k)
    lognorm = np.concatenate([logp[:k], [k * np.log(A) - gammaln(k + 1) - np.log(1 - a)]])
    mx = np.max(lognorm)
    res['queueLengthDist'] = np.exp(logp - (mx + np.log(np.sum(np.exp(lognorm - mx)))))
    Tccdf = lambda t: exp2_sojourn_ccdf(t, C, theta, mu)
    tPoints = as_row(tPoints)
    pct = as_row(pct)
    if tPoints is not None:
        t = np.maximum(tPoints, 0.0)
        res['tPoints'] = tPoints
        res['waitingTimeCdf'] = (tPoints >= 0) * (1 - C * np.exp(-theta * t))
        res['sojournTimeCdf'] = 1 - np.array([Tccdf(ti) for ti in tPoints])
    if pct is not None:
        res['percentiles'] = pct
        res['waitingTimePercentile'] = np.maximum(0, np.log(100 * C / (100 - pct)) / theta)
        res['sojournTimePercentile'] = np.array(
            [ccdf_inverse(Tccdf, 1 - r / 100, 50 / min(mu, theta)) for r in pct])
    res['analyzer'] = 'exact:M/M/%d' % k
    return res


def qsys_mmck(lambda_val: float, mu: float, c: int, K: int, tPoints=None,
              percentiles=None) -> Dict[str, float]:
    """
    Exact closed-form analysis of an M/M/c/K queue (finite capacity K, c servers).

    Port of MATLAB qsys_mmck.m. Stationary distribution (truncated Erlang form)::

        a = lambda/mu, rho = a/c
        p_n = a^n/n! * p0                 for 0 <= n <= c
        p_n = a^c/c! * rho^(n-c) * p0     for c <= n <= K

    with p0 normalizing the (K+1)-point distribution.

    Args:
        lambda_val: Poisson arrival rate (> 0)
        mu: Per-server exponential service rate (> 0)
        c: Number of servers (>= 1)
        K: System capacity, total jobs allowed (K >= c)

    Returns:
        dict with L, Lq, W, Wq, rho, P0 plus MATLAB-style aliases
        (meanQueueLength, meanQueueLengthQ, meanWaitingTime, meanSojournTime,
        utilization, throughput, lossProbability, queueLengthDist), and the
        MATLAB fields varQueueLength, arrivalDist, probWait,
        condMeanWaitingTime, varWaitingTime, varSojournTime; with tPoints the
        waiting/sojourn CDFs, with percentiles (in (0,100)) their percentiles.
    """
    from scipy.special import gammaln
    c = int(c)
    K = int(K)
    n = np.arange(K + 1)
    if lambda_val <= 0 or mu <= 0 or c < 1 or K < c:
        raise ValueError("qsys_mmck requires positive rates and 1 <= c <= K")
    log_a = np.log(lambda_val) - np.log(mu)
    logp = n * log_a - gammaln(np.minimum(n, c) + 1) - np.maximum(n - c, 0) * np.log(c)
    p = np.exp(logp - logp.max())
    S = float(np.sum(p))
    if not np.isfinite(S) or S <= 0:
        raise ValueError("qsys_mmck: stationary distribution failed to normalize")
    p = p / S

    levels = np.arange(K + 1)
    L = float(levels @ p)
    p_K = float(p[K])
    lambda_eff = lambda_val * np.sum(p[:K])
    n_waiting = np.maximum(0, levels - c)
    Lq = float(n_waiting @ p)
    util = lambda_eff / (c * mu)
    if lambda_eff > 0:
        Wq = Lq / lambda_eff
        W = L / lambda_eff
    else:
        Wq = 0.0
        W = 0.0

    out = {
        'L': L,
        'Lq': Lq,
        'W': W,
        'Wq': Wq,
        'rho': util,
        'P0': float(p[0]),
        'meanQueueLength': L,
        'meanQueueLengthQ': Lq,
        'meanWaitingTime': Wq,
        'meanSojournTime': W,
        'utilization': util,
        'throughput': lambda_eff,
        'lossProbability': p_K,
        'queueLengthDist': p,
    }
    out.update(_mmck_res(p, L, Wq, mu, c, K, tPoints, percentiles))
    return out


def _mmck_res(p, L, Wq, mu, c, K, tPoints, pct):
    """Fields MATLAB qsys_mmck adds: variance, arrival law, waiting-time law."""
    from line_solver.api.io.logging import line_error
    from ._exact_helpers import (as_row, ccdf_inverse, erlmix_wait_ccdf,
                                 erlmix_sojourn_ccdf)
    levels = np.arange(K + 1)
    res = {'varQueueLength': float((levels ** 2) @ p) - L ** 2}
    Pi = p[:K] / np.sum(p[:K])
    res['arrivalDist'] = Pi
    nw = np.arange(c, K)
    m = nw - c + 1
    Piw = Pi[nw]
    theta = c * mu
    probWait = float(np.sum(Piw))
    EW2 = float(np.sum(Piw * m * (m + 1))) / theta ** 2
    res['probWait'] = probWait
    res['condMeanWaitingTime'] = Wq / probWait if probWait > 0 else 0.0
    res['varWaitingTime'] = EW2 - Wq ** 2
    res['varSojournTime'] = EW2 - Wq ** 2 + 1 / mu ** 2
    tPoints = as_row(tPoints)
    pct = as_row(pct)
    Wccdf = lambda t: erlmix_wait_ccdf(t, Piw, m, theta)
    Tccdf = lambda t: erlmix_sojourn_ccdf(t, Pi, Piw, m, theta, mu, c)
    if tPoints is not None:
        res['tPoints'] = tPoints
        res['waitingTimeCdf'] = np.array([1 - Wccdf(t) for t in tPoints])
        res['sojournTimeCdf'] = np.array([1 - Tccdf(t) for t in tPoints])
    if pct is not None:
        if np.any((pct <= 0) | (pct >= 100)):
            line_error('qsys_mmck', 'percentiles must lie in (0, 100)')
        res['percentiles'] = pct
        hiT = (K + 50) / min(mu, theta)
        res['waitingTimePercentile'] = np.array([ccdf_inverse(Wccdf, 1 - r / 100, hiT) for r in pct])
        res['sojournTimePercentile'] = np.array([ccdf_inverse(Tccdf, 1 - r / 100, hiT) for r in pct])
    return res

def qsys_mg1(lambda_val: float, mu: float, cs: float, ES3=None,
             return_res: bool = False) -> Dict[str, float]:
    """
    Analyze M/G/1 queue using Pollaczek-Khinchine formula.

    Args:
        lambda_val: Arrival rate (lambda)
        mu: Service rate (mean service time = 1/mu)
        cs: Coefficient of variation of service time (std/mean)
        ES3: third moment of the service time; adds the Takacs variances
            varWaitingTime, varSojournTime, varQueueLengthQ, varQueueLength.
        return_res: also merge the MATLAB ``res`` fields (meanQueueLength,
            meanWaitingTime, probWait, ..., analyzer) into the returned dict;
            implied by ES3. Raises LINE:input:Unstable when rho >= 1.

    Returns:
        dict: Performance measures including:
            - L: Mean number in system
            - Lq: Mean number in queue
            - W: Mean response time
            - Wq: Mean waiting time
            - rho: Utilization (lambda/mu)

    Example:
        >>> result = qsys_mg1(0.5, 1.0, 1.0)  # cs=1 is exponential (M/M/1)
    """
    rho = lambda_val / mu
    want_res = return_res or ES3 is not None

    if rho >= 1.0:
        if want_res:
            from line_solver.api.io.logging import line_error
            line_error('qsys_mg1', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
        # saturated: no steady state, the mean response time is unbounded
        return {
            'L': np.inf,
            'Lq': np.inf,
            'W': np.inf,
            'Wq': np.inf,
            'rho': rho
        }

    # see _kb/03-api-layer.md for rationale
    cs2 = cs ** 2
    var_s = cs2 / (mu ** 2)

    Lq = (rho**2 + lambda_val**2 * var_s) / (2 * (1 - rho))
    L = Lq + rho

    # Waiting times via Little's law
    Wq = Lq / lambda_val
    W = L / lambda_val

    out = {
        'L': L,
        'Lq': Lq,
        'W': W,
        'Wq': Wq,
        'rho': rho
    }
    if want_res:
        out.update(_mg1_res(lambda_val, mu, cs, rho, ES3))
    return out


def _mg1_res(lambda_val, mu, cs, rho, ES3):
    """MATLAB qsys_mg1 ``res`` struct (stable case)."""
    ES = 1.0 / mu
    ES2 = (1 + cs ** 2) / mu ** 2
    EW = lambda_val * ES2 / (2 * (1 - rho))
    res = {
        'meanQueueLength': lambda_val * EW + rho,
        'meanQueueLengthQ': lambda_val * EW,
        'meanWaitingTime': EW,
        'meanSojournTime': EW + ES,
        'probWait': rho,
        'condMeanWaitingTime': EW / rho,
        'throughput': lambda_val,
        'utilization': rho,
    }
    if ES3 is not None:
        ES3 = float(ES3)
        t3 = lambda_val * ES3 / (3 * (1 - rho))
        VW = t3 + lambda_val ** 2 * ES2 ** 2 / (4 * (1 - rho) ** 2)
        h = lambda_val ** 2 * ES2 / (2 * (1 - rho))
        res['varWaitingTime'] = VW
        res['varSojournTime'] = VW + ES2 - ES ** 2
        res['varQueueLengthQ'] = lambda_val ** 2 * t3 + h ** 2 + h
        res['varQueueLength'] = (lambda_val ** 2 * t3 + h ** 2
                                 + lambda_val ** 2 * (3 - 2 * rho) * ES2 / (2 * (1 - rho))
                                 + rho * (1 - rho))
    res['analyzer'] = 'exact:M/G/1'
    return res

def qsys_gig1_rq(rho: float, mu: float, cs2: float, IaFun):
    """
    Robust Queueing (RQ) approximation for a single G/GI/1 queue partially
    characterized by its arrival rate, index of dispersion for counts (IDC) and
    the first two moments of the service time. Implements the mean steady-state
    workload

        Z* = sup_{x>=0} { -(1-rho) x + sqrt( 2 rho x (I_a(x) + c2_s) / mu ) }

    and the derived steady-state performance measures.

    Reference:
        W. Whitt and W. You (2018), "A Robust Queueing Network Analyzer Based on
        Indices of Dispersion", eqs. (13),(16)-(18).

    Args:
        rho: Traffic intensity lambda/mu (0<rho<1)
        mu: Service rate
        cs2: Service SCV c2_s
        IaFun: callable, IaFun(x) -> arrival IDC I_a(x) at time argument x>0

    Returns:
        Tuple (Z, W, Q, X) with mean workload E[Z], waiting time E[W], queue
        length E[Q] (waiting + in service), and number in system E[X].
    """
    if rho <= 0:
        return 0.0, 0.0, 0.0, 0.0
    if rho >= 1:
        return np.inf, np.inf, np.inf, np.inf
    lambda_val = rho * mu

    def negf(x):
        if x <= 0:
            return 0.0
        ia = float(IaFun(x))
        return -(-(1 - rho) * x + np.sqrt(max(0.0, 2 * rho * x * (ia + cs2) / mu)))

    # see _kb/03-api-layer.md for rationale
    xs = np.logspace(-6, 8, 200)
    fv = np.array([-negf(x) for x in xs])
    imax = int(np.argmax(fv))
    lo = xs[max(0, imax - 1)]
    hi = xs[min(len(xs) - 1, imax + 1)]
    from scipy.optimize import minimize_scalar
    res = minimize_scalar(negf, bounds=(lo, hi), method='bounded',
                          options={'xatol': 1e-10})
    Z = max(fv[imax], -res.fun)
    Z = max(Z, 0.0)

    # derived measures (eqs. 16-18)
    W = max(0.0, Z / rho - (cs2 + 1) / (2 * mu))
    Q = lambda_val * W          # E[Q] waiting (Little's law on waiting time)
    X = Q + rho                 # E[X] number in system including one in service
    return Z, W, Q, X


def qsys_gm1(sigma: float, mu: float, lambda_val=None, tPoints=None,
             percentiles=None, return_res: bool = False) -> Dict[str, float]:
    """
    Analyze G/M/1 queue (general arrivals, exponential service).

    Matches MATLAB qsys_gm1(sigma, mu) and JAR Qsys_gm1: the number of
    customers found by an arrival is geometric with parameter sigma, so the
    mean response time (time in system) is W = 1/(mu*(1-sigma)).

    Args:
        sigma: Root in (0,1) of sigma = A*(mu*(1-sigma)), where A* is the
            Laplace-Stieltjes transform of the interarrival-time
            distribution.
        mu: Service rate
        lambda_val: arrival rate; adds the time-average queue-length fields.
        tPoints, percentiles: waiting/sojourn CDFs and percentiles.
        return_res: also merge the MATLAB ``res`` fields (meanWaitingTime,
            varWaitingTime, ..., arrivalDist, analyzer) into the returned
            dict; implied by any option. Requires sigma in (0, 1).

    Returns:
        dict: {'W': mean response time}, plus the res fields when requested

    Note:
        To obtain sigma from the first two moments of the interarrival time,
        use qsys_gg1(lambda_val, mu, ca2, 1.0), which fits a two-moment
        renewal process and solves the fixed point.
    """
    W = 1.0 / ((1.0 - sigma) * mu)
    out = {'W': W}
    if (return_res or lambda_val is not None or tPoints is not None
            or percentiles is not None):
        out.update(_gm1_res(sigma, mu, W, lambda_val, tPoints, percentiles))
    return out


def _gm1_res(sigma, mu, W, lambda_val, tPoints, pct):
    """MATLAB qsys_gm1 ``res`` struct."""
    from line_solver.api.io.logging import line_error
    from ._exact_helpers import as_row
    if sigma <= 0 or sigma >= 1:
        line_error('qsys_gm1', 'sigma must lie in (0, 1)')
    theta = mu * (1 - sigma)
    nmax = max(1, int(np.ceil(np.log(1e-14) / np.log(sigma))))
    res = {
        'meanWaitingTime': sigma / theta,
        'varWaitingTime': sigma * (2 - sigma) / theta ** 2,
        'meanSojournTime': W,
        'varSojournTime': 1 / theta ** 2,
        'probWait': sigma,
        'condMeanWaitingTime': 1 / theta,
        'arrivalDist': (1 - sigma) * sigma ** np.arange(nmax + 1),
    }
    if lambda_val is not None:
        rho = lambda_val / mu
        res['meanQueueLength'] = rho / (1 - sigma)
        res['varQueueLength'] = rho * (1 + sigma - rho) / (1 - sigma) ** 2
        res['meanQueueLengthQ'] = rho * sigma / (1 - sigma)
        res['varQueueLengthQ'] = rho * sigma * (1 + sigma - rho * sigma) / (1 - sigma) ** 2
        res['throughput'] = lambda_val
        res['utilization'] = rho
        res['queueLengthDist'] = np.concatenate(
            [[1 - rho], rho * (1 - sigma) * sigma ** np.arange(nmax)])
    tPoints = as_row(tPoints)
    pct = as_row(pct)
    if tPoints is not None:
        t = np.maximum(tPoints, 0.0)
        res['tPoints'] = tPoints
        res['waitingTimeCdf'] = (tPoints >= 0) * (1 - sigma * np.exp(-theta * t))
        res['sojournTimeCdf'] = (tPoints >= 0) * (1 - np.exp(-theta * t))
    if pct is not None:
        res['percentiles'] = pct
        res['waitingTimePercentile'] = np.maximum(0, np.log(100 * sigma / (100 - pct)) / theta)
        res['sojournTimePercentile'] = np.log(100 / (100 - pct)) / theta
    res['analyzer'] = 'exact:GI/M/1'
    return res

def qsys_mminf(lambda_val: float, mu: float) -> Dict[str, float]:
    """
    Analyze M/M/inf queue (infinite servers / delay station).

    Args:
        lambda_val: Arrival rate (lambda)
        mu: Service rate

    Returns:
        dict: Performance measures including:
            - L: Mean number in system (= lambda/mu)
            - Lq: Mean number in queue (= 0)
            - W: Mean time in system (= 1/mu)
            - Wq: Mean waiting time (= 0)
            - P0: Probability of empty system
    """
    rho = lambda_val / mu

    return {
        'L': rho,
        'Lq': 0.0,
        'W': 1.0 / mu,
        'Wq': 0.0,
        'P0': np.exp(-rho)
    }

def qsys_mginf(lambda_val: float, mu: float, k: Optional[int] = None) -> Dict[str, Any]:
    """
    Analyze M/G/inf queue (infinite servers, general service).

    Performance is independent of service time distribution shape.
    Number of customers follows Poisson distribution.

    Args:
        lambda_val: Arrival rate (lambda)
        mu: Service rate (mean service time = 1/mu)
        k: Optional state for probability computation

    Returns:
        dict: Performance measures including:
            - L: Mean number in system
            - Lq: Mean number in queue (= 0)
            - W: Mean time in system (= 1/mu)
            - Wq: Mean waiting time (= 0)
            - P0: Probability of empty system
            - Pk: Probability of k customers (if k provided)
    """
    rho = lambda_val / mu

    result = {
        'L': rho,
        'Lq': 0.0,
        'W': 1.0 / mu,
        'Wq': 0.0,
        'P0': np.exp(-rho)
    }

    if k is not None:
        from operator import index
        from scipy.stats import poisson
        k = index(k)
        if k < 0:
            raise ValueError("k must be non-negative")
        result['Pk'] = float(poisson.pmf(k, rho))

    return result


def qsys_mmcc_retrial_fp(lambda_val: float, mu: float, c: int,
                          tol: float = 1e-10, maxiter: int = 10000,
                          p: float = 1.0, q: float = 1.0) -> Dict[str, float]:
    """
    Fixed-point approximation for M/M/c/c retrial queue.

    Customers arrive at rate lambda to a system with c servers (no waiting
    room), each with service rate mu. Blocked customers join an orbit and
    retry. Under the assumption that the retrial rate is small relative to
    the service rate, the total arrival flow (fresh + retrial) is
    approximated by a Poisson process with rate lambda + r, where r
    satisfies the fixed-point equation:

        r = (lambda + r) * B((lambda + r) / mu, c)

    and B(a, c) is the Erlang-B blocking probability for offered load a
    and c servers.

    With non-persistent customers (Phung-Duc 2019, Sec. 3.2), a blocked fresh
    customer joins the orbit with probability p and a blocked retrial customer
    returns to it with probability q. The orbit then sends retrials at rate

        r = lambda * p * B / (1 - q * B),   B = B((lambda + r)/mu, c),

    which is the equation above when p = q = 1. A fresh customer is lost with
    probability lossProb = B*(1-p) + B*p*(1-q)*B/(1-q*B), zero when p = q = 1.

    Args:
        lambda_val: Arrival rate
        mu: Service rate per server
        c: Number of servers (= capacity, no waiting room)
        tol: Convergence tolerance (default: 1e-10, None for default)
        maxiter: Maximum iterations (default: 10000, None for default)
        p: Probability that a blocked fresh customer joins the orbit (default: 1)
        q: Probability that a blocked retrial customer stays in the orbit (default: 1)

    Returns:
        dict: Performance measures including:
            - blocProb: Blocking probability
            - r: Additional arrival rate due to retrials
            - niter: Number of iterations to converge
            - lossProb: Probability that a fresh customer is eventually lost
            - rho: Offered load (lambda / (c * mu))
            - L: Mean number of busy servers

    Raises:
        LINE:input:Unstable when q = 1, p > 0 and lambda*p/mu >= c (the
        persistent orbit grows without bound and no fixed point exists).

    References:
        Cohen (1957), fixed-point approximation for M/M/c/c retrial queues.
        Phung-Duc, "Retrial Queueing Models: A Survey on Theory and
        Applications", 2019, Eq. (1).

    Example:
        >>> result = qsys_mmcc_retrial_fp(2.0, 1.0, 3)
        >>> print(f"Blocking: {result['blocProb']:.4f}")
    """
    if tol is None:
        tol = 1e-10
    if maxiter is None:
        maxiter = 10000
    if p is None:
        p = 1.0
    if q is None:
        q = 1.0
    if p < 0 or p > 1 or q < 0 or q > 1:
        raise ValueError("The join and persistence probabilities p and q must be in [0, 1].")
    if q >= 1 and p > 0 and lambda_val * p / mu >= c:
        # a persistent orbit grows without bound: no fixed point exists
        from line_solver.api.io.logging import line_error
        line_error('qsys_mmcc_retrial_fp',
                   'unstable retrial queue: lambda*p/mu = %g >= c = %d, the persistent orbit '
                   'grows without bound' % (lambda_val * p / mu, c), 'LINE:input:Unstable')
    r = 0.0
    niter = 0
    for i in range(1, maxiter + 1):
        niter = i
        a = (lambda_val + r) / mu  # offered load
        b = _erlang_b(c, a)
        # r = lambda*p*B + q*B*r, solved by the same iteration as Cohen's
        # r = (lambda + r)*B, to which it reduces when p = q = 1
        r_new = lambda_val * p * b + q * b * r
        if abs(r_new - r) < tol:
            r = r_new
            break
        r = r_new

    a_eff = (lambda_val + r) / mu
    blocProb = _erlang_b(c, a_eff)
    lossProb = blocProb * (1 - p) + blocProb * p * (1 - q) * blocProb / (1 - q * blocProb)
    rho = lambda_val / (c * mu)
    L = a_eff * (1 - blocProb)

    return {
        'blocProb': blocProb,
        'r': r,
        'niter': niter,
        'lossProb': lossProb,
        'rho': rho,
        'L': L,
    }


def _retrial_policy(policy):
    """Normalize a retrial policy (RetrialPolicy, int or text) to its int value."""
    from line_solver.lang.base import RetrialPolicy
    if policy is None:
        return int(RetrialPolicy.LINEAR)
    if isinstance(policy, str):
        return int(RetrialPolicy.from_text(policy))
    return int(policy)


def qsys_retrial_isstable(lambda_val, mu, c: int, alpha, policy=None, p=None, q=None,
                          gamma=None, maxOrbit=-1):
    """
    Stability (positive recurrence) of the M/M/c/c retrial queue.

    Poisson arrivals of rate lambda, c exponential servers of rate mu and
    exponential retrials. lambda and mu may be vectors, one entry per class.

    Args:
        lambda_val: Arrival rate(s)
        mu: Service rate(s) per server
        c: Number of servers (no waiting room)
        alpha: Retrial rate(s); per orbiting customer under LINEAR, of the
            whole orbit under CONSTANT
        policy: RetrialPolicy.LINEAR (default) or RetrialPolicy.CONSTANT
        p: Prob. that a blocked fresh customer joins the orbit (default 1)
        q: Prob. that a blocked retrial customer stays in the orbit (default 1)
        gamma: Orbit abandonment rate per orbiting customer (default 0)
        maxOrbit: Orbit capacity, -1 or inf for unbounded (default -1)

    Returns:
        tuple: (isStable, margin, reason). margin is the slack of the condition
        (positive iff stable; inf when the orbit cannot grow without bound).

    Conditions:
        A finite orbit, gamma > 0, or q < 1 under LINEAR always gives a stable
        chain. LINEAR with q = 1 and gamma = 0: stable iff
        sum_k lambda_k*p_k/mu_k < c (Falin and Templeton 1997, Sec. 2.1).
        CONSTANT, single class, gamma = 0: with x = B((lambda+alpha)/mu, c),
        stable iff lambda*p*x < alpha*(1-x) + alpha*(1-q)*x (Artalejo,
        Gomez-Corral and Neuts 2001 for p = q = 1). A multiclass queue under
        CONSTANT, or one mixing self-limiting and persistent classes, is refused.

    References:
        G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
        J. R. Artalejo, A. Gomez-Corral and M. F. Neuts, Analysis of multiserver
        queues with constant retrial rate, EJOR 135 (2001) 569-581.
        T. Phung-Duc, Retrial queueing models: a survey on theory and
        applications, arXiv:1906.09560, 2019.
    """
    from line_solver.api.io.logging import line_error
    from line_solver.lang.base import RetrialPolicy
    lam = np.atleast_1d(np.asarray(lambda_val, dtype=float)).ravel()
    K = lam.size
    pol = _retrial_policy(policy)

    def _expand(v, default, name):
        if v is None:
            return default * np.ones(K)
        v = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
        if v.size == 0:
            return default * np.ones(K)
        if v.size == 1:
            return v[0] * np.ones(K)
        if v.size != K:
            line_error('qsys_retrial_isstable',
                       '%s must be a scalar or have one entry per class (%d).' % (name, K))
        return v

    p = _expand(p, 1.0, 'p')
    q = _expand(q, 1.0, 'q')
    gamma = _expand(gamma, 0.0, 'gamma')
    mu = _expand(mu, 1.0, 'mu')
    alpha = _expand(alpha, 0.0, 'alpha')
    if (np.any(lam < 0) or np.any(mu <= 0) or c < 1 or np.any((p < 0) | (p > 1))
            or np.any((q < 0) | (q > 1)) or np.any(gamma < 0)):
        line_error('qsys_retrial_isstable',
                   'Invalid input: rates must be positive, c >= 1, and p, q in [0, 1].')
    if maxOrbit is None:
        maxOrbit = -1
    if np.isfinite(maxOrbit) and maxOrbit >= 0:
        return True, np.inf, 'finite orbit: the chain is finite'
    self_limiting = (gamma > 0) | ((pol == int(RetrialPolicy.LINEAR)) & (q < 1)) | (p == 0) | (lam == 0)
    if np.all(self_limiting):
        return True, np.inf, 'every orbit loses customers at a rate growing with its size'
    if pol == int(RetrialPolicy.LINEAR):
        if np.any(self_limiting):
            line_error('qsys_retrial_isstable',
                       'No known stability condition for a multiclass retrial queue that mixes '
                       'persistent classes with self-limiting ones (q < 1 or orbit impatience).',
                       'LINE:unsupported:Retrial')
        if np.any(alpha <= 0):
            return False, -np.inf, 'LINEAR retrial with zero retrial rate: the orbit never empties'
        margin = float(c - np.sum(lam * p / mu))
        return margin > 0, margin, 'LINEAR retrial, persistent orbit: sum(lambda.*p./mu) < c'
    elif pol == int(RetrialPolicy.CONSTANT):
        if K > 1:
            line_error('qsys_retrial_isstable',
                       'No known necessary-and-sufficient stability condition for a multiclass '
                       'retrial queue under the CONSTANT policy.', 'LINE:unsupported:Retrial')
        a0, l0, m0, p0, q0 = alpha[0], lam[0], mu[0], p[0], q[0]
        if a0 <= 0:
            return False, -np.inf, 'CONSTANT retrial with zero retrial rate: the orbit never empties'
        x = _erlang_b(int(c), (l0 + a0) / m0)
        margin = float(a0 * (1 - x) + a0 * (1 - q0) * x - l0 * p0 * x)
        return (margin > 0, margin,
                'CONSTANT retrial: lambda*p*x < alpha*(1-x) + alpha*(1-q)*x, '
                'x = ErlangB((lambda+alpha)/mu, c)')
    line_error('qsys_retrial_isstable', 'Unknown retrial policy %d.' % pol)


def qsys_mg11_retrial(lambda_val: float, mu: float, cs: float, nu: float, policy=None):
    """
    Exact mean performance of the M/G/1/1 retrial queue.

    Poisson arrivals of rate lambda, one server with a general service time of
    rate mu and squared coefficient of variation cs^2, no waiting room, and
    blocked customers that join an orbit and retry after exponential delays.

    LINEAR (default, classical): each orbiting customer retries at rate nu.
    Falin and Templeton (1997, Sec. 1.3):
        E[Norb] = lambda^2*b2/(2*(1-rho)) + lambda*rho/(nu*(1-rho)),  rho < 1.
    CONSTANT: the orbit retries at rate nu whatever its size. With
    a = nu/(lambda+nu),
        E[N] = (rho*(1-rho) + lambda^2*b2/2) / (a - rho),  rho < a.

    Returns:
        tuple: (N, Norb, R, U, res) with N the mean number in system, Norb the
        mean number in orbit, R = N/lambda, U = rho, and res a dict with
        meanQueueLength, meanOrbitLength, meanResponseTime, meanOrbitTime,
        utilization, probIdle, probBlock, meanRetrials (LINEAR only, else nan),
        probEmpty (CONSTANT only, else nan), throughput and policy.

    References:
        G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
        T. Phung-Duc, Retrial queueing models: a survey on theory and
        applications, arXiv:1906.09560, 2019, Sec. 3.1.
    """
    from line_solver.api.io.logging import line_error
    from line_solver.lang.base import RetrialPolicy
    pol = _retrial_policy(policy)
    if lambda_val <= 0 or mu <= 0 or cs < 0 or nu <= 0:
        line_error('qsys_mg11_retrial',
                   'Rates must be positive and the coefficient of variation non-negative.')
    rho = lambda_val / mu
    b2 = (1 + cs ** 2) / mu ** 2  # second moment of the service time
    if pol == int(RetrialPolicy.LINEAR):
        if rho >= 1:
            line_error('qsys_mg11_retrial', 'unstable retrial queue: rho = %g >= 1' % rho,
                       'LINE:input:Unstable')
        Norb = lambda_val ** 2 * b2 / (2 * (1 - rho)) + lambda_val * rho / (nu * (1 - rho))
    elif pol == int(RetrialPolicy.CONSTANT):
        a = nu / (lambda_val + nu)
        if rho >= a:
            line_error('qsys_mg11_retrial',
                       'unstable retrial queue: rho = %g >= nu/(lambda+nu) = %g' % (rho, a),
                       'LINE:input:Unstable')
        Norb = (rho * (1 - rho) + lambda_val ** 2 * b2 / 2) / (a - rho) - rho
    else:
        line_error('qsys_mg11_retrial', 'Unknown retrial policy %d.' % pol)
    U = rho
    N = Norb + rho
    R = N / lambda_val
    res = {
        'meanQueueLength': N,
        'meanOrbitLength': Norb,
        'meanResponseTime': R,
        'meanOrbitTime': Norb / lambda_val,
        'utilization': U,
        'probIdle': 1 - rho,
        'probBlock': rho,
        # Blocked arrivals all enter eventually; under LINEAR the orbit attempts
        # at rate nu*E[Norb], so the failed retrials per customer follow from the
        # mean. Under CONSTANT this needs the whole service law: not reported.
        'meanRetrials': (max(nu * Norb - lambda_val * rho, 0.0) / lambda_val
                         if pol == int(RetrialPolicy.LINEAR) else np.nan),
        'probEmpty': (1 - rho * (lambda_val + nu) / nu
                      if pol == int(RetrialPolicy.CONSTANT) else np.nan),
        'throughput': lambda_val,
        'policy': pol,
    }
    return N, Norb, R, U, res


def qsys_mm11_retrial(lambda_val: float, mu: float, nu: float, policy=None, nmax=None):
    """
    Exact stationary distribution of the M/M/1/1 retrial queue.

    Poisson arrivals of rate lambda, one exponential server of rate mu, no
    waiting room, and exponential retrials from an unbounded orbit. P0[n] is
    the probability that the server is idle with n customers in orbit, P1[n]
    that it is busy with n in orbit, for n = 0..nmax (default: the smallest
    nmax leaving a tail mass below 1e-12). N and Norb are the exact means.

    LINEAR (default): the orbit retries at rate n*nu; given the server state
    the orbit size is negative binomial (Falin and Templeton 1997, Sec. 1.2).
    CONSTANT: the orbit retries at rate nu when it is not empty; levels decay
    geometrically with ratio r = lambda*(lambda+nu)/(mu*nu) (Fayolle 1986),
    stable iff r < 1.

    Returns:
        tuple: (P0, P1, N, Norb) with P0, P1 numpy arrays.

    References:
        G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
        G. Fayolle, A simple telephone exchange with delayed feedbacks, 1986.
        T. Phung-Duc, Retrial queueing models: a survey on theory and
        applications, arXiv:1906.09560, 2019.
    """
    from line_solver.api.io.logging import line_error
    from line_solver.lang.base import RetrialPolicy
    pol = _retrial_policy(policy)
    if lambda_val <= 0 or mu <= 0 or nu <= 0:
        line_error('qsys_mm11_retrial', 'Rates must be positive.')
    rho = lambda_val / mu
    tail_tol = 1e-12
    if pol == int(RetrialPolicy.LINEAR):
        if rho >= 1:
            line_error('qsys_mm11_retrial', 'unstable retrial queue: rho = %g >= 1' % rho,
                       'LINE:input:Unstable')
        a = lambda_val / nu
        Norb = rho ** 2 / (1 - rho) + lambda_val * rho / (nu * (1 - rho))
        c0 = (1 - rho) ** (a + 1)
        P0 = [c0]
        P1 = [rho * c0]
        t0 = 1.0
        t1 = 1.0
        n = 0
        mass = P0[0] + P1[0]
        while (nmax is None and 1 - mass > tail_tol) or (nmax is not None and n < nmax):
            n += 1
            t0 = t0 * rho * (a + n - 1) / n
            t1 = t1 * rho * (a + n) / n
            P0.append(c0 * t0)
            P1.append(rho * c0 * t1)
            mass += P0[-1] + P1[-1]
            if n > 1e7:
                line_error('qsys_mm11_retrial',
                           'Orbit distribution did not reach the tail tolerance within 1e7 levels.')
        P0 = np.array(P0)
        P1 = np.array(P1)
    elif pol == int(RetrialPolicy.CONSTANT):
        r = lambda_val * (lambda_val + nu) / (mu * nu)
        if r >= 1:
            line_error('qsys_mm11_retrial',
                       'unstable retrial queue: lambda*(lambda+nu)/(mu*nu) = %g >= 1' % r,
                       'LINE:input:Unstable')
        g = lambda_val / (lambda_val + nu)
        p00 = 1 / (1 + g * r / (1 - r) + rho / (1 - r))
        if nmax is None:
            nmax = max(0, int(np.ceil(np.log(tail_tol * (1 - r)) / np.log(r)))) if r > 0 else 0
        n = np.arange(int(nmax) + 1)
        P1 = rho * r ** n * p00
        P0 = g * r ** n * p00
        P0[0] = p00
        # E[orbit] = sum_n n (P0+P1) = (g + rho) p00 r/(1-r)^2
        Norb = (g + rho) * p00 * r / (1 - r) ** 2
    else:
        line_error('qsys_mm11_retrial', 'Unknown retrial policy %d.' % pol)
    N = Norb + rho
    return P0, P1, N, Norb


def qsys_mg11_retrial_ht(lambda_val: float, mu: float, cs: float, nu: float, policy=None):
    """
    Heavy-traffic approximation of the orbit size of the M/G/1/1 retrial queue.

    The number in orbit is approximately Gamma(shape, scale).

    LINEAR (default). Falin (Falin and Templeton 1997, Sec. 3.7; Phung-Duc
    2019, Sec. 3.1): as rho -> 1, (1-rho)*Norb converges to a Gamma law with
    scale lambda^2*b2/2 and shape 1 + 2/(nu*lambda*b2). The approximation
    keeps that scale over (1-rho) and takes the shape 1 + 2*rho/(nu*lambda*b2),
    which has the same limit and reproduces the exact mean of
    qsys_mg11_retrial at every rho < 1.
    CONSTANT: shape 1 and scale equal to the exact mean orbit size.

    Returns:
        tuple: (shape, scale, meanOrb, varOrb).

    References:
        G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman & Hall, 1997.
        T. Phung-Duc, Retrial queueing models: a survey on theory and
        applications, arXiv:1906.09560, 2019.
    """
    from line_solver.lang.base import RetrialPolicy
    pol = _retrial_policy(policy)
    _, Norb, _, _, _ = qsys_mg11_retrial(lambda_val, mu, cs, nu, pol)  # validates and checks stability
    rho = lambda_val / mu
    b2 = (1 + cs ** 2) / mu ** 2
    if pol == int(RetrialPolicy.LINEAR):
        scale = lambda_val ** 2 * b2 / (2 * (1 - rho))
        shape = 1 + 2 * rho / (nu * lambda_val * b2)
    else:
        shape = 1.0
        scale = Norb
    return shape, scale, shape * scale, shape * scale ** 2

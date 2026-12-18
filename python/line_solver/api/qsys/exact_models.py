"""
Exact analysis of classical single-queue models.

Native Python ports of the MATLAB files matlab/src/api/qsys/qsys_<name>.m:

    Finite source:      qsys_mmckk (M/M/c/K/K), qsys_mg1kk (M/G/1/K/K),
                        qsys_ddckk (D/D/c/K/K), qsys_engset (M/G/c/c/K)
    Loss and PS:        qsys_mmcc (Erlang B), qsys_mgc_ps (M/G/c-PS)
    M/G/1 variants:     qsys_mg1_setup, qsys_mg1_exceptional, qsys_mg1_busy,
                        qsys_mg1_conservation
    Priorities, SJF:    qsys_mg1_prio_pr, qsys_mmc_prio, qsys_mg1_sjf
    Renewal arrivals:   qsys_gimc (GI/M/c)
    Special services:   qsys_md1, qsys_mer1 (M/E_r/1), qsys_mh21 (M/H2/1)

Functions that MATLAB declares as ``result = f(...)`` return a dict with the
MATLAB field names; functions declared ``[W, ..., res] = f(...)`` return the
same tuple, ``res`` being a dict. MATLAB name-value options are keyword
arguments with the MATLAB option names (tPoints, percentiles, nmax, ES3, lst,
sPoints); the MATLAB 'lambda' option is ``lambda_val``.

References:
    J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021.
    L. Takacs, Introduction to the Theory of Queues, 1962.
    A. Cobham, Priority assignment in waiting line problems, 1954.
    H. Takagi, Queueing Analysis, Vol. 1, 1991.
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaln, gammainc, gammaincc
from scipy.integrate import cumulative_trapezoid, trapezoid

from line_solver.api.io.logging import line_error, line_warning
from ._exact_helpers import (ccdf_inverse, nchoosek_r, _binom_row, as_row, check_percentiles,
                             erlmix_wait_ccdf, erlmix_sojourn_ccdf,
                             exp2_sojourn_ccdf, is_distribution)


def _is_pos_scalar(x):
    return np.isscalar(x) and np.isreal(x) and float(x) > 0


def _is_pos_int(x):
    return np.isscalar(x) and float(x) >= 1 and float(x) == np.floor(float(x))


def _col(x):
    return np.atleast_1d(np.asarray(x, dtype=float)).flatten()


# ---------------------------------------------------------------- finite source

def qsys_mmckk(alpha, mu, c, K, tPoints=None, percentiles=None):
    """Exact analysis of the finite-source M/M/c/K/K (machine repair) queue.

    K sources each operate for an Exp(alpha) time before requesting service
    from c Exp(mu) FCFS servers, 1 <= c <= K. Returns the MATLAB struct
    fields: meanQueueLength, varQueueLength, meanQueueLengthQ,
    meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
    probWait, condMeanWaitingTime, throughput, utilization, meanOperating,
    queueLengthDist, arrivalDist, analyzer, and with tPoints / percentiles
    the waiting and sojourn CDFs / percentiles.

    Reference: J. Sztrik, Basic Queueing Theory, 2021, Secs. 3.2 and 3.4.
    """
    if not _is_pos_scalar(alpha):
        line_error('qsys_mmckk', 'alpha must be a positive real scalar')
    if not _is_pos_scalar(mu):
        line_error('qsys_mmckk', 'mu must be a positive real scalar')
    if not _is_pos_int(c):
        line_error('qsys_mmckk', 'c must be a positive integer')
    if not (np.isscalar(K) and K >= c and float(K) == np.floor(float(K))):
        line_error('qsys_mmckk', 'K must be an integer >= c')
    pct = check_percentiles('qsys_mmckk', percentiles)
    tPoints = as_row(tPoints)
    alpha = float(alpha); mu = float(mu); c = int(c); K = int(K)

    # Stationary distribution in log space (binomials and factorials overflow)
    n = np.arange(K + 1)
    logp = gammaln(K + 1) - gammaln(n + 1) - gammaln(K - n + 1) + n * np.log(alpha / mu)
    hi = n > c
    logp[hi] = logp[hi] + gammaln(n[hi] + 1) - gammaln(c + 1) - (n[hi] - c) * np.log(c)
    p = np.exp(logp - np.max(logp))
    p = p / np.sum(p)

    L = float(n @ p)
    L2 = float((n ** 2) @ p)
    Lq = float(np.maximum(n - c, 0) @ p)
    X = alpha * (K - L)
    Pi = (K - n[:K]) * p[:K] / (K - L)

    # Waiting time: Erlang(m, theta), m = n-c+1 phases after an arrival seeing n >= c
    theta = c * mu
    nw = np.arange(c, K)
    m = nw - c + 1
    Piw = Pi[nw]
    probWait = float(np.sum(Piw))
    EW = float(np.sum(Piw * m)) / theta
    EW2 = float(np.sum(Piw * m * (m + 1))) / theta ** 2

    result = {
        'meanQueueLength': L,
        'varQueueLength': L2 - L ** 2,
        'meanQueueLengthQ': Lq,
        'meanWaitingTime': EW,
        'varWaitingTime': EW2 - EW ** 2,
        'meanSojournTime': EW + 1 / mu,
        'varSojournTime': EW2 - EW ** 2 + 1 / mu ** 2,
        'probWait': probWait,
        'condMeanWaitingTime': EW / probWait if probWait > 0 else 0.0,
        'throughput': X,
        'utilization': X / (c * mu),
        'meanOperating': K - L,
        'queueLengthDist': p,
        'arrivalDist': Pi,
    }
    Wccdf = lambda t: erlmix_wait_ccdf(t, Piw, m, theta)
    Tccdf = lambda t: erlmix_sojourn_ccdf(t, Pi, Piw, m, theta, mu, c)
    if tPoints is not None:
        result['tPoints'] = tPoints
        result['waitingTimeCdf'] = np.array([1 - Wccdf(t) for t in tPoints])
        result['sojournTimeCdf'] = np.array([1 - Tccdf(t) for t in tPoints])
    if pct is not None:
        result['percentiles'] = pct
        hiT = (K + 50) / min(mu, theta)  # ccdf at hiT is below 1e-12 for any r < 100
        result['waitingTimePercentile'] = np.array([ccdf_inverse(Wccdf, 1 - r / 100, hiT) for r in pct])
        result['sojournTimePercentile'] = np.array([ccdf_inverse(Tccdf, 1 - r / 100, hiT) for r in pct])
    result['analyzer'] = 'exact:M/M/%d/%d/%d' % (c, K, K)
    return result


def _engset_dist(beta, c, K):
    n = np.arange(c + 1)
    logp = gammaln(K + 1) - gammaln(n + 1) - gammaln(K - n + 1) + n * np.log(beta)
    p = np.exp(logp - np.max(logp))
    return p / np.sum(p)


def qsys_engset(alpha, mu, c, K):
    """Exact analysis of the Engset loss system M/G/c/c/K.

    K sources idle for Exp(alpha) times, c servers with mean service 1/mu and
    no waiting room, c <= K. Returns timeCongestion (P_C[K]), callCongestion
    (P_C[K-1]), offeredRate, throughput, meanBusyServers, varBusyServers,
    utilization, meanSojournTime, queueLengthDist, analyzer.

    References: T. O. Engset, 1918; J. Sztrik, Basic Queueing Theory, Sec. 3.1.
    """
    if not _is_pos_scalar(alpha):
        line_error('qsys_engset', 'alpha must be a positive real scalar')
    if not _is_pos_scalar(mu):
        line_error('qsys_engset', 'mu must be a positive real scalar')
    if not _is_pos_int(c):
        line_error('qsys_engset', 'c must be a positive integer')
    if not (np.isscalar(K) and K >= c and float(K) == np.floor(float(K))):
        line_error('qsys_engset', 'K must be an integer >= c')
    alpha = float(alpha); mu = float(mu); c = int(c); K = int(K)
    beta = alpha / mu
    p = _engset_dist(beta, c, K)
    if K > 1:
        pK1 = _engset_dist(beta, min(c, K - 1), K - 1)
        # with K-1 others and c = K servers a request is never lost
        callCong = float(pK1[-1]) if c <= K - 1 else 0.0
    else:
        callCong = 0.0
    n = np.arange(c + 1)
    EN = float(n @ p)
    return {
        'timeCongestion': float(p[-1]),
        'callCongestion': callCong,
        'offeredRate': alpha * (K - EN),
        'throughput': mu * EN,
        'meanBusyServers': EN,
        'varBusyServers': float((n ** 2) @ p) - EN ** 2,
        'utilization': EN / c,
        'meanSojournTime': 1 / mu,
        'queueLengthDist': p,
        'analyzer': 'exact:Engset M/G/%d/%d/%d' % (c, c, K),
    }


def qsys_mg1kk(alpha, K, svc, ES=None, means_only=False):
    """Exact analysis of the finite-source M/G/1/K/K queue (Takacs).

    K sources with Exp(alpha) operating times share one FCFS server whose
    service law is given by ``svc``, a Distribution or an LST callable (then
    the mean service time ES is required). P_0 follows from Takacs' formula;
    the queue-length law from the chain embedded at service completions.
    Returns meanQueueLength, varQueueLength, meanQueueLengthQ,
    meanWaitingTime, meanSojournTime, throughput, utilization, meanOperating,
    queueLengthDist, arrivalDist, analyzer. Raises LINE:numerical:Cancellation
    when the alternating arrival sums lose accuracy.

    With ``means_only`` the departure-epoch chain is skipped: the means are the
    Takacs sum and never read it, so a caller wanting only them (the MVA
    finite-source analyzer) pays O(K) rather than O(K^3) and gets no accuracy
    warning; queueLengthDist, arrivalDist and varQueueLength are then NaN, as
    when the chain is withdrawn.

    Reference: L. Takacs, 1962; J. Sztrik, Basic Queueing Theory, Sec. 3.5.
    """
    if not _is_pos_scalar(alpha):
        line_error('qsys_mg1kk', 'alpha must be a positive real scalar')
    if not _is_pos_int(K):
        line_error('qsys_mg1kk', 'K must be a positive integer')
    if is_distribution(svc):
        lst = lambda s: svc.evalLST(s)
        ES = float(svc.getMean())
    elif callable(svc):
        if ES is None or not np.isscalar(ES) or ES <= 0:
            line_error('qsys_mg1kk', 'with an LST handle the mean service time ES must be given')
        lst = svc
    else:
        line_error('qsys_mg1kk', 'svc must be a Distribution or an LST function handle')
    alpha = float(alpha); K = int(K); ES = float(ES)

    Bs = np.array([float(np.real(lst(k * alpha))) for k in range(K + 1)])  # Bs[k] = LST(k alpha)

    cK = _binom_row(K - 1)
    Bn = 1.0
    S = 1.0
    for nn in range(1, K):
        Bn = Bn * (1 - Bs[nn]) / Bs[nn]
        S = S + cK[nn] * Bn
    P0 = 1 / (1 + K * alpha * ES * S)
    X = (1 - P0) / ES
    ET = K / X - 1 / alpha
    EW = ET - ES

    result = {
        'meanQueueLength': X * ET,
        'varQueueLength': np.nan,
        'meanQueueLengthQ': X * EW,
        'meanWaitingTime': EW,
        'meanSojournTime': ET,
        'throughput': X,
        'utilization': 1 - P0,
        'meanOperating': K - X * ET,
        'queueLengthDist': np.full(K + 1, np.nan),
        'arrivalDist': np.full(K, np.nan),
        'analyzer': 'exact:M/G/1/%d/%d' % (K, K),
    }
    if means_only:
        return result

    # binomial rows 0..K-1, once: the chain reads them O(K^3) times
    C = [_binom_row(n) for n in range(K)]
    P = np.zeros((K, K))
    for j in range(K):
        if j == 0:
            nop = K - 1
            base = 0
        else:
            nop = K - j
            base = j - 1
        for i in range(nop + 1):
            acc = 0.0
            for l in range(i + 1):
                acc += (-1) ** l * C[i][l] * Bs[nop - i + l]
            P[j, base + i] += C[nop][i] * acc
    P = np.maximum(P, 0)
    P = P / np.sum(P, axis=1, keepdims=True)
    A = np.vstack([P.T - np.eye(K), np.ones((1, K))])
    b = np.concatenate([np.zeros(K), [1.0]])
    Pi = np.linalg.lstsq(A, b, rcond=None)[0]

    pn = np.zeros(K + 1)
    pn[:K] = X * Pi / ((K - np.arange(K)) * alpha)
    pn[K] = 1 - np.sum(pn[:K])
    if abs(pn[0] - P0) > 1e-6 * max(P0, 1e-12) or pn[K] < -1e-9:
        # the means above are the Takacs sum of positive terms and do not read
        # the chain, so only the distribution is withdrawn
        line_warning('qsys_mg1kk',
                     ('the embedded-chain distribution disagrees with the Takacs P_0 (%g vs %g): '
                      'the alternating arrival sums lost accuracy at K=%d; queueLengthDist, arrivalDist '
                      'and varQueueLength are returned as NaN, the means are unaffected.')
                     % (pn[0], P0, K))
        pn = np.full(K + 1, np.nan)
        Pi = np.full(K, np.nan)
    else:
        pn[K] = max(pn[K], 0.0)

    n = np.arange(K + 1)
    result['varQueueLength'] = float((n ** 2) @ pn) - float(n @ pn) ** 2
    result['queueLengthDist'] = pn
    result['arrivalDist'] = Pi
    return result


def qsys_ddckk(EO, ES, c, K):
    """Exact analysis of the deterministic finite-source D/D/c/K/K queue.

    K sources with constant operating time EO, c servers with constant service
    time ES. After the transient the system is periodic with per-server
    utilization a = min(1, K/(c(1+EO/ES))). Returns meanQueueLength,
    meanQueueLengthQ, meanWaitingTime, meanSojournTime, throughput,
    utilization, meanOperating, analyzer.

    Reference: J. Sztrik, Basic Queueing Theory, 2021, Sec. 3.3.
    """
    if not (np.isscalar(EO) and np.isreal(EO) and EO >= 0):
        line_error('qsys_ddckk', 'EO must be a non-negative real scalar')
    if not _is_pos_scalar(ES):
        line_error('qsys_ddckk', 'ES must be a positive real scalar')
    if not _is_pos_int(c):
        line_error('qsys_ddckk', 'c must be a positive integer')
    if not (np.isscalar(K) and K >= c and float(K) == np.floor(float(K))):
        line_error('qsys_ddckk', 'K must be an integer >= c')
    EO = float(EO); ES = float(ES); c = int(c); K = int(K)
    z = EO / ES
    a = min(1.0, K / (c * (1 + z)))
    X = c * a / ES
    ET = K / X - EO
    EW = max(ET - ES, 0.0)
    ET = EW + ES
    return {
        'meanQueueLength': X * ET,
        'meanQueueLengthQ': X * EW,
        'meanWaitingTime': EW,
        'meanSojournTime': ET,
        'throughput': X,
        'utilization': a,
        'meanOperating': X * EO,
        'analyzer': 'exact:D/D/%d/%d/%d' % (c, K, K),
    }


# ------------------------------------------------------------- loss and PS

def qsys_mmcc(lambda_val, mu, c):
    """Exact analysis of the Erlang loss system M/M/c/c (insensitive: M/G/c/c).

    Returns blockingProb (Erlang B), throughput, lostRate, offeredTraffic,
    carriedTraffic, overflowTraffic, meanQueueLength, varQueueLength,
    utilization, meanSojournTime, queueLengthDist, analyzer.
    """
    if not _is_pos_scalar(lambda_val):
        line_error('qsys_mmcc', 'lambda must be a positive scalar')
    if not _is_pos_scalar(mu):
        line_error('qsys_mmcc', 'mu must be a positive scalar')
    if not _is_pos_int(c):
        line_error('qsys_mmcc', 'c must be a positive integer')
    lambda_val = float(lambda_val); mu = float(mu); c = int(c)
    A = lambda_val / mu
    B = 1.0
    for k in range(1, c + 1):
        B = A * B / (k + A * B)
    n = np.arange(c + 1)
    logp = n * np.log(A) - gammaln(n + 1)
    p = np.exp(logp - np.max(logp))
    p = p / np.sum(p)
    EN = A * (1 - B)
    return {
        'blockingProb': B,
        'throughput': lambda_val * (1 - B),
        'lostRate': lambda_val * B,
        'offeredTraffic': A,
        'carriedTraffic': EN,
        'overflowTraffic': A * B,
        'meanQueueLength': EN,
        'varQueueLength': float((n ** 2) @ p) - EN ** 2,
        'utilization': EN / c,
        'meanSojournTime': 1 / mu,
        'queueLengthDist': p,
        'analyzer': 'exact:M/M/%d/%d' % (c, c),
    }


def qsys_mgc_ps(lambda_val, mu, c):
    """Exact analysis of the M/G/c processor-sharing queue (insensitive).

    The queue-length law equals that of M/M/c. Returns meanQueueLength,
    varQueueLength, meanSojournTime, throughput, utilization,
    queueLengthDist, tailRatio, analyzer.
    """
    if not _is_pos_scalar(lambda_val):
        line_error('qsys_mgc_ps', 'lambda must be a positive scalar')
    if not _is_pos_scalar(mu):
        line_error('qsys_mgc_ps', 'mu must be a positive scalar')
    if not _is_pos_int(c):
        line_error('qsys_mgc_ps', 'c must be a positive integer')
    lambda_val = float(lambda_val); mu = float(mu); c = int(c)
    A = lambda_val / mu
    a = A / c
    if a >= 1:
        line_error('qsys_mgc_ps', 'unstable system: lambda/(c mu) = %g >= 1' % a,
                   'LINE:input:Unstable')
    B = 1.0
    for k in range(1, c + 1):
        B = A * B / (k + A * B)
    C = c * B / (c - A * (1 - B))
    EQ = C * a / (1 - a)
    VQ = a * C * (1 + a - a * C) / (1 - a) ** 2
    EN = EQ + A
    VN = VQ + A * (1 + C)

    n = np.arange(c + 1)
    logp = n * np.log(A) - gammaln(n + 1)
    logpc = logp[-1]
    ntail = max(0, int(np.ceil(np.log(1e-14 * (1 - a)) / np.log(a))))
    logp = np.concatenate([logp, logpc + np.arange(1, ntail + 1) * np.log(a)])
    lognorm = np.concatenate([logp[:c], [logpc - np.log(1 - a)]])
    mx = np.max(lognorm)
    logP0 = -(mx + np.log(np.sum(np.exp(lognorm - mx))))
    pn = np.exp(logp + logP0)
    return {
        'meanQueueLength': EN,
        'varQueueLength': VN,
        'meanSojournTime': EN / lambda_val,
        'throughput': lambda_val,
        'utilization': a,
        'queueLengthDist': pn,
        'tailRatio': a,
        'analyzer': 'exact:M/G/%d-PS' % c,
    }


# ------------------------------------------------------------ M/G/1 variants

def qsys_mg1_setup(lambda_val, mu, cs, EU, EU2=None):
    """M/G/1 with a setup time at the start of each busy period.

    EU is the mean setup time (then EU2, its second moment, is required) or a
    setup Distribution. Returns (W, Wq, U, Q, res), res holding
    meanWaitingTime, meanSojournTime, meanQueueLength, meanQueueLengthQ,
    utilization, probIdle, probSetup, analyzer.

    Reference: H. Takagi, Queueing Analysis, Vol. 1, 1991, Sec. 2.3.
    """
    if is_distribution(EU):
        Udist = EU
        EU = float(Udist.getMean())
        EU2 = float(Udist.getVar()) + EU ** 2
    else:
        if EU2 is None or not np.isscalar(EU2):
            line_error('qsys_mg1_setup',
                       'qsys_mg1_setup needs the second moment EU2 of the setup time after EU, '
                       'or a setup Distribution in place of EU', 'LINE:input:Argument')
    if not (np.isscalar(lambda_val) and lambda_val > 0 and np.isscalar(mu) and mu > 0
            and np.isscalar(cs) and cs >= 0):
        line_error('qsys_mg1_setup', 'lambda and mu must be positive scalars and cs non-negative',
                   'LINE:input:Argument')
    EU = float(EU); EU2 = float(EU2)
    if EU < 0 or EU2 < EU ** 2 - 1e-12 * max(1, EU ** 2):
        line_error('qsys_mg1_setup', 'setup moments must satisfy EU >= 0 and EU2 >= EU^2',
                   'LINE:input:Argument')
    rho = lambda_val / mu
    if rho >= 1:
        line_error('qsys_mg1_setup', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
    ES2 = (1 + cs ** 2) / mu ** 2
    Wq = lambda_val * ES2 / (2 * (1 - rho)) + (2 * EU + lambda_val * EU2) / (2 * (1 + lambda_val * EU))
    W = Wq + 1 / mu
    U = rho
    Q = lambda_val * W
    res = {
        'meanWaitingTime': Wq,
        'meanSojournTime': W,
        'meanQueueLength': Q,
        'meanQueueLengthQ': lambda_val * Wq,
        'utilization': rho,
        'probIdle': (1 - rho) / (1 + lambda_val * EU),
        'probSetup': (1 - rho) * lambda_val * EU / (1 + lambda_val * EU),
        'analyzer': 'exact:M/G/1-setup',
    }
    return W, Wq, U, Q, res


def qsys_mg1_exceptional(lambda_val, mu, cs, muf, csf):
    """M/G/1 with exceptional first service (Welch).

    A customer starting a busy period has service rate muf and SCV csf^2, the
    others rate mu and SCV cs^2. Returns (W, Wq, U, Q, res), res holding
    meanWaitingTime, meanSojournTime, meanQueueLength, meanQueueLengthQ,
    utilization, probEmpty, rhoFirst, rhoOther, analyzer.
    """
    vals = (lambda_val, mu, cs, muf, csf)
    if (any(not np.isscalar(v) for v in vals) or lambda_val <= 0 or mu <= 0 or muf <= 0
            or cs < 0 or csf < 0):
        line_error('qsys_mg1_exceptional',
                   'lambda, mu, muf must be positive scalars and cs, csf non-negative',
                   'LINE:input:Argument')
    EB = 1 / mu
    EB2 = (1 + cs ** 2) / mu ** 2
    EBf = 1 / muf
    EBf2 = (1 + csf ** 2) / muf ** 2
    if lambda_val * EB >= 1:
        line_error('qsys_mg1_exceptional', 'unstable system: lambda E[B] = %g >= 1' % (lambda_val * EB),
                   'LINE:input:Unstable')
    x = (1 - lambda_val * EB) / (1 + lambda_val * EBf - lambda_val * EB)
    rhof = lambda_val * x * EBf
    rho = lambda_val * (1 - x) * EB
    Wq = (rhof * EBf2 / (2 * EBf) + rho * EB2 / (2 * EB)) / (1 - lambda_val * EB)
    W = Wq + x * EBf + (1 - x) * EB
    U = rhof + rho
    Q = lambda_val * W
    res = {'meanWaitingTime': Wq, 'meanSojournTime': W, 'meanQueueLength': Q,
           'meanQueueLengthQ': lambda_val * Wq, 'utilization': U, 'probEmpty': x,
           'rhoFirst': rhof, 'rhoOther': rho, 'analyzer': 'exact:M/G/1-exceptional'}
    return W, Wq, U, Q, res


def qsys_mg1_busy(lambda_val, mu, cs, ES3=None, lst=None, sPoints=None):
    """Busy-period measures of the M/G/1 queue.

    Returns a dict with meanBusyPeriod, varBusyPeriod, thirdMomentBusyPeriod
    (with ES3), meanServed, varServed, meanIdlePeriod, busyFraction,
    busyPeriodRate, and with sPoints (needs the service LST ``lst``) the busy
    period LST at sPoints from the Takacs fixed point, plus analyzer.
    """
    if not (np.isscalar(lambda_val) and lambda_val > 0 and np.isscalar(mu) and mu > 0
            and np.isscalar(cs) and cs >= 0):
        line_error('qsys_mg1_busy', 'lambda and mu must be positive scalars and cs non-negative',
                   'LINE:input:Argument')
    sPoints = as_row(sPoints)
    rho = lambda_val / mu
    if rho >= 1:
        line_error('qsys_mg1_busy', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
    ES = 1 / mu
    ES2 = (1 + cs ** 2) / mu ** 2
    EBP = ES / (1 - rho)
    EBP2 = ES2 / (1 - rho) ** 3
    res = {'meanBusyPeriod': EBP, 'varBusyPeriod': EBP2 - EBP ** 2}
    if ES3 is not None:
        res['thirdMomentBusyPeriod'] = ES3 / (1 - rho) ** 4 + 3 * lambda_val * ES2 ** 2 / (1 - rho) ** 5
    res['meanServed'] = 1 / (1 - rho)
    res['varServed'] = (rho * (1 - rho) + lambda_val ** 2 * ES2) / (1 - rho) ** 3
    res['meanIdlePeriod'] = 1 / lambda_val
    res['busyFraction'] = rho
    res['busyPeriodRate'] = lambda_val * (1 - rho)
    if sPoints is not None:
        if lst is None:
            line_error('qsys_mg1_busy', "sPoints needs the service LST (option 'lst')",
                       'LINE:input:Argument')
        if np.any(sPoints < 0):
            line_error('qsys_mg1_busy', 'sPoints must be non-negative', 'LINE:input:Argument')
        v = np.zeros(len(sPoints))
        for k, s in enumerate(sPoints):
            b = 0.0
            for _ in range(100000):
                bn = float(np.real(lst(s + lambda_val - lambda_val * b)))
                if abs(bn - b) <= 1e-14:
                    b = bn
                    break
                b = bn
            v[k] = b
        res['sPoints'] = sPoints
        res['busyPeriodLst'] = v
    res['analyzer'] = 'exact:M/G/1-busy'
    return res


def qsys_mg1_conservation(lambda_val, mu, cs, W=None):
    """Kleinrock's M/G/1 conservation law for work-conserving disciplines.

    Returns (V, res): V = rho * sum(lambda E[S^2]) / (2(1-rho)) is the
    invariant sum_i rho_i W_i of the waiting times of any non-preemptive
    work-conserving discipline; res holds invariant, fcfsWaitingTime and
    residual (sum rho_i W_i - V for the given per-class waiting times W, NaN
    without W).
    """
    lambda_val = _col(lambda_val); mu = _col(mu); cs = _col(cs)
    if (not (len(lambda_val) == len(mu) == len(cs)) or np.any(lambda_val <= 0)
            or np.any(mu <= 0) or np.any(cs < 0)):
        line_error('qsys_mg1_conservation',
                   'lambda, mu, cs must be equal-length, lambda and mu positive, cs non-negative',
                   'LINE:input:Argument')
    rho_i = lambda_val / mu
    rho = float(np.sum(rho_i))
    if rho >= 1:
        line_error('qsys_mg1_conservation', 'unstable system: rho = %g >= 1' % rho,
                   'LINE:input:Unstable')
    lES2 = float(np.sum(lambda_val * (1 + cs ** 2) / mu ** 2))
    V = rho * lES2 / (2 * (1 - rho))
    res = {'invariant': V, 'fcfsWaitingTime': V / rho, 'residual': np.nan}
    if W is not None and np.size(W) > 0:
        W = _col(W)
        if len(W) != len(lambda_val):
            line_error('qsys_mg1_conservation', 'W must have one entry per class',
                       'LINE:input:Argument')
        res['residual'] = float(np.sum(rho_i * W)) - V
    return V, res


# --------------------------------------------------------- priorities and SJF

def qsys_mg1_prio_pr(lambda_val, mu, cs, ES3=None):
    """M/G/1 with preemptive-resume priorities (class 1 highest).

    W_i = E[S_i]/(1-sigma_{i-1}) + sum_{j<=i} lambda_j E[S_j^2] /
    (2 (1-sigma_{i-1})(1-sigma_i)). Returns (W, rho, res): rho = Q/(1+Q),
    res holds meanSojournTime, meanWaitingTime, meanQueueLength,
    utilization, varSojournTime (with ES3), analyzer.

    Reference: H. Takagi, Queueing Analysis, Vol. 1, 1991, Sec. 3.5.
    """
    lambda_val = _col(lambda_val); mu = _col(mu); cs = _col(cs)
    if not (len(lambda_val) == len(mu) == len(cs)):
        line_error('qsys_mg1_prio_pr', 'lambda, mu and cs must have the same length',
                   'LINE:input:Argument')
    if np.any(lambda_val <= 0) or np.any(mu <= 0) or np.any(cs < 0):
        line_error('qsys_mg1_prio_pr', 'lambda and mu must be positive and cs non-negative',
                   'LINE:input:Argument')
    R = len(lambda_val)
    ES = 1 / mu
    ES2 = (1 + cs ** 2) / mu ** 2
    rho_i = lambda_val * ES
    if np.sum(rho_i) >= 1:
        line_error('qsys_mg1_prio_pr', 'unstable system: rho = %g >= 1' % np.sum(rho_i),
                   'LINE:input:Unstable')
    sig = np.concatenate([[0.0], np.cumsum(rho_i)])  # sig[i] = sigma_{i-1}, sig[i+1] = sigma_i
    M2 = np.concatenate([[0.0], np.cumsum(lambda_val * ES2)])
    W = np.zeros(R)
    for i in range(R):
        W[i] = ES[i] / (1 - sig[i]) + M2[i + 1] / (2 * (1 - sig[i]) * (1 - sig[i + 1]))
    Q = float(np.sum(lambda_val * W))
    rho = Q / (1 + Q)
    res = {
        'meanSojournTime': W,
        'meanWaitingTime': W - ES,
        'meanQueueLength': lambda_val * W,
        'utilization': float(np.sum(rho_i)),
    }
    if ES3 is not None:
        ES3 = _col(ES3)
        if len(ES3) != R:
            line_error('qsys_mg1_prio_pr', 'ES3 must have one entry per class', 'LINE:input:Argument')
        M3 = np.concatenate([[0.0], np.cumsum(lambda_val * ES3)])
        V = np.zeros(R)
        for i in range(R):
            a = 1 - sig[i]
            b = 1 - sig[i + 1]
            V[i] = ((ES2[i] - ES[i] ** 2) / a ** 2 + ES[i] * M2[i] / a ** 3 + M3[i + 1] / (3 * a ** 2 * b)
                    + M2[i + 1] ** 2 / (4 * a ** 2 * b ** 2) + M2[i + 1] * M2[i] / (2 * a ** 3 * b))
        res['varSojournTime'] = V
    res['analyzer'] = 'exact:M/G/1-prio-pr'
    return W, rho, res


def qsys_mmc_prio(lambda_val, mu, c):
    """M/M/c with non-preemptive (HOL) priorities and a common service rate.

    Wq_i = (C/(c mu)) / ((1-sigma_{i-1})(1-sigma_i)), sigma_i the cumulative
    load per server, C the Erlang-C probability. Returns (W, rho, res): res
    holds meanSojournTime, meanWaitingTime, meanQueueLength, probWait,
    utilization, analyzer.

    Reference: A. Cobham, Priority assignment in waiting line problems, 1954.
    """
    lambda_val = _col(lambda_val)
    if np.any(lambda_val <= 0) or not np.isscalar(mu) or mu <= 0:
        line_error('qsys_mmc_prio', 'lambda must be positive and mu a positive scalar',
                   'LINE:input:Argument')
    if not _is_pos_int(c):
        line_error('qsys_mmc_prio', 'c must be a positive integer', 'LINE:input:Argument')
    mu = float(mu); c = int(c)
    A = float(np.sum(lambda_val)) / mu
    if A >= c:
        line_error('qsys_mmc_prio', 'unstable system: lambda/(c mu) = %g >= 1' % (A / c),
                   'LINE:input:Unstable')
    B = 1.0
    for k in range(1, c + 1):
        B = A * B / (k + A * B)
    C = c * B / (c - A * (1 - B))
    sig = np.concatenate([[0.0], np.cumsum(lambda_val)]) / (c * mu)
    R = len(lambda_val)
    Wq = np.zeros(R)
    for i in range(R):
        Wq[i] = (C / (c * mu)) / ((1 - sig[i]) * (1 - sig[i + 1]))
    W = Wq + 1 / mu
    Q = float(np.sum(lambda_val * W))
    rho = Q / (1 + Q)
    res = {'meanSojournTime': W, 'meanWaitingTime': Wq, 'meanQueueLength': lambda_val * W,
           'probWait': C, 'utilization': A / c, 'analyzer': 'exact:M/M/%d-prio' % c}
    return W, rho, res


def qsys_mg1_sjf(lambda_val, mu, cs):
    """M/G/1 with non-preemptive shortest-job-first scheduling.

    Phipps' conditional waiting time W(x) = (sum lambda E[S^2]/2) /
    (1 - rho(x))^2, rho(x) the load of jobs no longer than x, is averaged over
    each class's job-size law, fitted to (1/mu, cs^2) as in qsys_mg1_srpt.
    Returns (W, rho_total, res): rho_total = Q/(1+Q), res holds
    meanSojournTime, meanWaitingTime, meanQueueLength, utilization,
    conservationResidual, analyzer.

    Reference: T. E. Phipps, Machine repair as a priority waiting-line
    problem, Operations Research 4(1), 1956.
    """
    from .scheduling import _srpt_fit, _srpt_pdf
    lambda_val = _col(lambda_val); mu = _col(mu); cs = _col(cs)
    if not (len(lambda_val) == len(mu) == len(cs)):
        line_error('qsys_mg1_sjf', 'lambda, mu and cs must have the same length', 'LINE:input:Argument')
    if np.any(lambda_val <= 0) or np.any(mu <= 0) or np.any(cs < 0):
        line_error('qsys_mg1_sjf', 'lambda and mu must be positive, cs non-negative',
                   'LINE:input:Argument')
    K = len(lambda_val)
    lambda_total = float(np.sum(lambda_val))
    p = lambda_val / lambda_total
    rho_util = float(np.sum(lambda_val / mu))
    if rho_util >= 1:
        line_error('qsys_mg1_sjf', 'unstable system: rho = %g >= 1' % rho_util, 'LINE:input:Unstable')
    if np.any(cs == 0) or np.all(cs == 1):
        # The size quadrature evaluates exponential truncated moments analytically.
        # A deterministic class puts an atom in the size law, which the grid
        # below cannot carry (the Tijms fit needs cs > 0, and the trapezoid
        # rule smears the jump of rho(x)). Use the exact quadrature over the
        # same two-moment laws plus the point mass, with rho-(x) and rho+(x) at
        # an atom (equal sizes served FCFS), as MATLAB does.
        from .scheduling import _sizequad
        lES2 = float(np.sum(lambda_val * (1 + cs ** 2) / mu ** 2))
        Wq = _sizequad(lambda_val, mu, cs, 'sjf')
        W = Wq + 1 / mu
        Q = float(np.sum(lambda_val * W))
        resid = (float(np.sum(lambda_val * _sizequad(lambda_val, mu, cs, 'sjfx')))
                 - rho_util * lES2 / (2 * (1 - rho_util)))
        res = {'meanSojournTime': W, 'meanWaitingTime': Wq, 'meanQueueLength': lambda_val * W,
               'utilization': rho_util, 'conservationResidual': resid,
               'analyzer': 'exact:M/G/1-SJF' if np.all(cs == 0) else 'two-moment:M/G/1-SJF'}
        return W, Q / (1 + Q), res
    fits = [_srpt_fit(mu[r], cs[r]) for r in range(K)]
    rate_min = min(f['rate_min'] for f in fits)
    rate_max = max(f['rate_max'] for f in fits)
    xmax = 40.0 / rate_min
    for f in fits:
        if f['type'] == 'erlmix':
            # An Erlang-k phase rate does not bound the law, whose mass sits
            # near k/rate: also cover k + 15 sqrt(k) phases, or the grid ends
            # before the mean once k > 40 (cs < 0.16 gave W ~ 0).
            xmax = max(xmax, (f['k'] + 15.0 * np.sqrt(f['k'])) / f['rate'])
    N = int(min(2000000, max(20000, np.ceil(200.0 * rate_max / rate_min))))
    x = np.linspace(0.0, xmax, N + 1)
    fmix = np.zeros(N + 1)
    for r in range(K):
        fmix = fmix + p[r] * _srpt_pdf(fits[r], x)
    rho_x = lambda_total * cumulative_trapezoid(x * fmix, x, initial=0.0)
    denom = np.maximum(1.0 - rho_x, 1e-12)
    lES2 = float(np.sum(lambda_val * (1 + cs ** 2) / mu ** 2))
    Wx = (lES2 / 2) / denom ** 2
    Wq = np.array([trapezoid(Wx * _srpt_pdf(fits[r], x), x) for r in range(K)])
    W = Wq + 1 / mu
    Q = float(np.sum(lambda_val * W))
    rho_total = Q / (1 + Q)
    res = {
        'meanSojournTime': W,
        'meanWaitingTime': Wq,
        'meanQueueLength': lambda_val * W,
        'utilization': rho_util,
        'conservationResidual': (lambda_total * trapezoid(x * fmix * Wx, x)
                                 - rho_util * lES2 / (2 * (1 - rho_util))),
        'analyzer': 'two-moment:M/G/1-SJF',
    }
    return W, rho_total, res


# ----------------------------------------------------------- GI/M/c

def _gimc_ratio(lst, mu, c, j, omega, gjj):
    """R_j = (c(1-g_j) - j) / (c(1-omega) - j) of the Takacs boundary constants.

    With eps = c(1-omega) - j the numerator is eps + c(omega - g_j), and
    omega = LST(mu(j+eps)), g_j = LST(mu j), so R_j = 1 + c(LST(mu(j+eps)) -
    LST(mu j))/eps. When c(1-omega) is an integer j the two factors vanish
    together (g_j = omega) and the quotient is 0/0; the singularity is removable
    and the limit is 1 + c mu LST'(mu j). Near it both factors are rounding
    noise, so for |eps| < 1e-5 the second-order expansion
    1 + c mu L' + c mu^2 eps L''/2 is used, with L' from a five-point and L''
    from a three-point central difference at step 1e-3 mu j.
    """
    eps = c * (1 - omega) - j
    if abs(eps) >= 1e-5:
        return (c * (1 - gjj) - j) / eps
    s0 = j * mu
    h = 1e-3 * s0
    L = lambda s: float(np.real(lst(s)))
    l1 = (L(s0 - 2 * h) - 8 * L(s0 - h) + 8 * L(s0 + h) - L(s0 + 2 * h)) / (12 * h)
    l2 = (L(s0 - h) - 2 * gjj + L(s0 + h)) / (h * h)
    return 1 + c * mu * l1 + c * mu * mu * eps * l2 / 2


def qsys_gimc(LA, mu, c, lambda_val=None, tPoints=None, percentiles=None, nmax=None):
    """Exact analysis of the GI/M/c queue (Takacs).

    LA is the interarrival law, a Distribution or an LST callable (then the
    arrival rate lambda_val is required); mu the per-server rate; c the
    number of servers. omega solves omega = LA(c mu (1-omega)). Returns
    meanQueueLength, varQueueLength, meanQueueLengthQ, varQueueLengthQ,
    meanWaitingTime, varWaitingTime, meanSojournTime, varSojournTime,
    probWait, condMeanWaitingTime, throughput, utilization, omega,
    queueLengthDist, arrivalDist, analyzer, and with tPoints / percentiles the
    waiting and sojourn CDFs / percentiles. Raises LINE:numerical:Cancellation
    when the alternating sums for the arrival law lose accuracy.

    Reference: L. Takacs, Introduction to the Theory of Queues, 1962;
    J. Sztrik, Basic Queueing Theory, 2021, Sec. 2.11.
    """
    tPoints = as_row(tPoints)
    pct = check_percentiles('qsys_gimc', percentiles)
    if is_distribution(LA):
        lst = lambda s: LA.evalLST(s)
        if lambda_val is None:
            lambda_val = 1 / float(LA.getMean())
    elif callable(LA):
        lst = LA
        if lambda_val is None:
            line_error('qsys_gimc', "with an LST handle the arrival rate must be given with 'lambda'")
    else:
        line_error('qsys_gimc', 'the interarrival law must be a Distribution or an LST function handle')
    if not np.isscalar(mu) or mu <= 0:
        line_error('qsys_gimc', 'mu must be a positive scalar')
    if not _is_pos_int(c):
        line_error('qsys_gimc', 'c must be a positive integer')
    lambda_val = float(lambda_val); mu = float(mu); c = int(c)
    A = lambda_val / mu
    if A >= c:
        line_error('qsys_gimc', 'unstable system: lambda/(c mu) = %g >= 1' % (A / c),
                   'LINE:input:Unstable')
    g = lambda w: float(np.real(lst(c * mu * (1 - w)))) - w
    d = 1e-3
    while g(1 - d) >= 0 and d > 1e-15:
        d = d / 10
    if g(1 - d) >= 0:
        line_error('qsys_gimc', 'could not bracket the root omega in (0,1)', 'LINE:numerical:Root')
    omega = brentq(g, 0.0, 1 - d, xtol=1e-16, maxiter=500)

    gj = np.array([float(np.real(lst(j * mu))) for j in range(1, c + 1)])
    Cj = np.cumprod(gj / (1 - gj))
    terms = np.zeros(c)
    for j in range(1, c + 1):
        terms[j - 1] = (nchoosek_r(c, j) * _gimc_ratio(lst, mu, c, j, omega, gj[j - 1])
                        / (Cj[j - 1] * (1 - gj[j - 1])))
    D = 1 / (1 / (1 - omega) + np.sum(terms))
    Cn = np.concatenate([[1.0], Cj])
    Un = np.array([D * Cn[nn] * np.sum(terms[nn:c]) for nn in range(c)])  # Un[n] = U_n
    if nmax is None:
        nmax = c + max(1, int(np.ceil(np.log(1e-14 * (1 - omega))
                                      / np.log(max(omega, np.finfo(float).tiny)))))
    nmax = max(int(nmax), c)
    Pi = np.zeros(nmax + 1)  # Pi[n] = Pi_n
    for nn in range(nmax + 1):
        if nn >= c - 1:
            Pi[nn] = D * omega ** (nn - c)
        else:
            s = 0.0
            for ii in range(nn, c):
                s += (-1) ** (ii - nn) * nchoosek_r(ii, nn) * Un[ii]
            Pi[nn] = s
    PiTot = float(np.sum(Pi[:c - 1])) + D * omega ** (-1) / (1 - omega)  # exact tail from c-1
    if not abs(PiTot - 1) <= 1e-8 or np.any(Pi[:max(c - 1, 1)] < -1e-10):  # NaN fails too
        line_error('qsys_gimc',
                   ('the arrival distribution does not normalize (sum = %.12g): the alternating '
                    'sums lost accuracy at c = %d') % (PiTot, c), 'LINE:numerical:Cancellation')
    Pi = np.maximum(Pi, 0)

    Pn = np.zeros(nmax + 1)
    for nn in range(1, nmax + 1):
        Pn[nn] = A * Pi[nn - 1] / min(nn, c)
    jj = np.arange(1, c)
    Pn[0] = 1 - A / c - A * float(np.sum(Pi[jj - 1] * (1 / jj - 1 / c)))

    PW = D / (1 - omega)
    theta = c * mu * (1 - omega)
    EW = PW / theta
    EW2 = 2 * PW / theta ** 2
    VW = EW2 - EW ** 2
    tailc = (A / c) * D  # P_{c+1+k} = tailc * omega^k
    EQ = tailc / (1 - omega) ** 2
    EQ2 = tailc * (1 + omega) / (1 - omega) ** 3
    m = c + 1
    n0 = np.arange(c + 1)
    EN2 = (float((n0 ** 2) @ Pn[:c + 1])
           + tailc * (m ** 2 / (1 - omega) + 2 * m * omega / (1 - omega) ** 2
                      + omega * (1 + omega) / (1 - omega) ** 3))
    EN = EQ + A

    result = {
        'meanQueueLength': EN,
        'varQueueLength': EN2 - EN ** 2,
        'meanQueueLengthQ': EQ,
        'varQueueLengthQ': EQ2 - EQ ** 2,
        'meanWaitingTime': EW,
        'varWaitingTime': VW,
        'meanSojournTime': EW + 1 / mu,
        'varSojournTime': VW + 1 / mu ** 2,
        'probWait': PW,
        'condMeanWaitingTime': 1 / theta,
        'throughput': lambda_val,
        'utilization': A / c,
        'omega': omega,
        'queueLengthDist': Pn,
        'arrivalDist': Pi,
    }
    Tccdf = lambda t: exp2_sojourn_ccdf(t, PW, theta, mu)
    if tPoints is not None:
        t = np.maximum(tPoints, 0.0)
        Wccdf = (tPoints < 0) + (tPoints >= 0) * PW * np.exp(-theta * t)
        result['tPoints'] = tPoints
        result['waitingTimeCdf'] = 1 - Wccdf
        result['sojournTimeCdf'] = 1 - np.array([Tccdf(ti) for ti in tPoints])
    if pct is not None:
        result['percentiles'] = pct
        result['waitingTimePercentile'] = np.maximum(0, np.log(PW / (1 - pct / 100)) / theta)
        hi = 50 / min(mu, theta)
        result['sojournTimePercentile'] = np.array([ccdf_inverse(Tccdf, 1 - r / 100, hi) for r in pct])
    result['analyzer'] = 'exact:GI/M/%d' % c
    return result


# ------------------------------------------------------- special services

def _parse_nmax_opts(caller, tPoints, percentiles):
    return as_row(tPoints), check_percentiles(caller, percentiles)


def qsys_md1(lambda_val, mu, nmax=None):
    """Exact analysis of the M/D/1 queue.

    Returns the qsys_mg1 res fields with the deterministic third moment
    (variances included) plus queueLengthDist from the level-crossing
    recursion of the embedded chain, and analyzer 'exact:M/D/1'.
    """
    from .basic import qsys_mg1
    if not (np.isscalar(lambda_val) and lambda_val > 0 and np.isscalar(mu) and mu > 0):
        line_error('qsys_md1', 'lambda and mu must be positive scalars')
    lambda_val = float(lambda_val); mu = float(mu)
    rho = lambda_val / mu
    if rho >= 1:
        line_error('qsys_md1', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
    m = _mg1_res_only(qsys_mg1(lambda_val, mu, 0.0, ES3=1 / mu ** 3))

    cap = 100000 if nmax is None else int(nmax)
    P = np.zeros(cap + 1)
    P[0] = 1 - rho
    a0 = np.exp(-rho)
    Ab = gammainc(np.arange(cap + 1) + 1.0, rho)  # Ab[k] = Abar_k = P(Poisson(rho) > k)
    zero = np.nonzero(Ab == 0)[0]
    if zero.size:
        Ab[zero[0]:] = 0.0
    mass = P[0]
    last = cap
    for n in range(1, cap + 1):
        s = P[0] * Ab[n - 1]
        if n > 1:
            s += float(np.dot(P[1:n], Ab[n - 1:0:-1]))
        P[n] = s / a0
        mass += P[n]
        if nmax is None and 1 - mass < 1e-14:
            last = n
            break
    P = P[:last + 1]
    result = dict(m)
    result['queueLengthDist'] = P
    result['analyzer'] = 'exact:M/D/1'
    return result


_MG1_BASE_KEYS = ('L', 'Lq', 'W', 'Wq', 'rho')


def _mg1_res_only(d):
    """Keep only the MATLAB res fields of a qsys_mg1 dict."""
    return {k: v for k, v in d.items() if k not in _MG1_BASE_KEYS}


def qsys_mer1(lambda_val, mu, r, tPoints=None, percentiles=None, nmax=None):
    """Exact analysis of the M/E_r/1 queue (Erlang-r service, phase rate mu).

    Solves the phase process by the r roots of
    mu z^{r+1} - (lambda+mu) z^r + lambda inside the unit disk. Returns the
    qsys_mg1 res fields plus queueLengthDist, phaseDist, roots, coeffs, and
    with tPoints / percentiles the waiting and sojourn CDFs / percentiles,
    analyzer 'exact:M/E<r>/1'.
    """
    from .basic import qsys_mg1
    tPoints, pct = _parse_nmax_opts('qsys_mer1', tPoints, percentiles)
    if not (np.isscalar(lambda_val) and lambda_val > 0 and np.isscalar(mu) and mu > 0):
        line_error('qsys_mer1', 'lambda and mu must be positive scalars')
    if not _is_pos_int(r):
        line_error('qsys_mer1', 'r must be a positive integer')
    lambda_val = float(lambda_val); mu = float(mu); r = int(r)
    rho = lambda_val * r / mu
    if rho >= 1:
        line_error('qsys_mer1', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
    x = np.roots(np.concatenate([[mu, -(lambda_val + mu)], np.zeros(r - 1), [lambda_val]]))
    x = x[np.abs(x) < 1 - 1e-10]
    if len(x) != r:
        line_error('qsys_mer1', 'found %d roots inside the unit disk, expected %d' % (len(x), r),
                   'LINE:numerical:Root')
    x = x.astype(complex)
    ck = np.zeros(r, dtype=complex)
    for k in range(r):
        others = np.delete(x, k)
        ck[k] = (1 - rho) / np.prod(1 - others / x[k])
    ES = r / mu
    ES2 = r * (r + 1) / mu ** 2
    ES3 = r * (r + 1) * (r + 2) / mu ** 3
    m = _mg1_res_only(qsys_mg1(lambda_val, 1 / ES, np.sqrt(ES2 / ES ** 2 - 1), ES3=ES3))

    xmax = float(np.max(np.abs(x)))
    if nmax is None:
        nph = int(np.ceil(np.log(1e-14 * (1 - xmax) / np.max(np.abs(ck))) / np.log(xmax))) + r
        nph = max(nph, r)
        nlev = int(np.ceil(nph / r))
    else:
        nlev = int(nmax)
    nph = nlev * r
    nn = np.arange(nph + 1)[:, None]
    p = np.real(np.sum(ck[None, :] * x[None, :] ** nn, axis=1))
    p = np.maximum(p, 0)
    q = np.zeros(nlev + 1)
    q[0] = p[0]
    for i in range(1, nlev + 1):
        q[i] = np.sum(p[(i - 1) * r + 1: i * r + 1])

    result = dict(m)
    result['queueLengthDist'] = q
    result['phaseDist'] = p
    result['roots'] = x
    result['coeffs'] = ck
    w = ck * x / (1 - x)
    Wccdf = lambda t: 1.0 if t < 0 else float(np.real(np.sum(w * np.exp(-mu * (1 - x) * t))))
    kk = np.arange(nph + 1) + r
    Tccdf = lambda t: 1.0 if t < 0 else float(np.sum(p * gammaincc(kk, mu * max(t, 0.0))))
    if tPoints is not None:
        result['tPoints'] = tPoints
        result['waitingTimeCdf'] = np.array([1 - Wccdf(t) for t in tPoints])
        result['sojournTimeCdf'] = np.array([1 - Tccdf(t) for t in tPoints])
    if pct is not None:
        result['percentiles'] = pct
        hi = 50 / (mu * (1 - xmax))
        result['waitingTimePercentile'] = np.array([ccdf_inverse(Wccdf, 1 - rr / 100, hi) for rr in pct])
        result['sojournTimePercentile'] = np.array([ccdf_inverse(Tccdf, 1 - rr / 100, hi) for rr in pct])
    result['analyzer'] = 'exact:M/E%d/1' % r
    return result


def qsys_mh21(lambda_val, p1, mu1, mu2, tPoints=None, percentiles=None, nmax=None):
    """Exact analysis of the M/H2/1 queue.

    Service is Exp(mu1) with probability p1 and Exp(mu2) otherwise. The
    queue-length law is a mix of two geometric terms with the roots of a
    quadratic; waiting and sojourn times are two-exponential mixtures.
    Returns the qsys_mg1 res fields plus queueLengthDist, roots,
    sojournRates, sojournWeights, waitingWeights, and with tPoints /
    percentiles the CDFs / percentiles, analyzer 'exact:M/H2/1'.
    """
    from .basic import qsys_mg1
    tPoints, pct = _parse_nmax_opts('qsys_mh21', tPoints, percentiles)
    if not (np.isscalar(lambda_val) and lambda_val > 0 and np.isscalar(mu1) and mu1 > 0
            and np.isscalar(mu2) and mu2 > 0):
        line_error('qsys_mh21', 'lambda, mu1 and mu2 must be positive scalars')
    if not (np.isscalar(p1) and 0 <= p1 <= 1):
        line_error('qsys_mh21', 'p1 must lie in [0, 1]')
    lambda_val = float(lambda_val); p1 = float(p1); mu1 = float(mu1); mu2 = float(mu2)
    p2 = 1 - p1
    rho = lambda_val * (p1 / mu1 + p2 / mu2)
    if rho >= 1:
        line_error('qsys_mh21', 'unstable system: rho = %g >= 1' % rho, 'LINE:input:Unstable')
    a1 = lambda_val / mu1
    a2 = lambda_val / mu2
    z = np.sort(np.real(np.roots([a1 * a2, -(a1 + a2 + a1 * a2), 1 + a1 + a2 - rho])))
    z1, z2 = float(z[0]), float(z[1])
    if abs(z1 - z2) < 1e-10 * max(1, abs(z2)):
        line_error('qsys_mh21', 'the two roots coincide; use qsys_mg1 or qsys_mm1 for this service law',
                   'LINE:numerical:Root')
    C1 = (z1 - 1) * (1 - rho * z2) / (z1 - z2)
    C2 = (z2 - 1) * (1 - rho * z1) / (z2 - z1)
    mua = lambda_val * (z1 - 1)
    mub = lambda_val * (z2 - 1)
    pia = C1 * z1 / (z1 - 1)
    pib = C2 * z2 / (z2 - 1)
    hp = lambda s: 1 - lambda_val * (p1 * mu1 / (mu1 + s) ** 2 + p2 * mu2 / (mu2 + s) ** 2)
    wa = -(1 - rho) / hp(-mua)
    wb = -(1 - rho) / hp(-mub)

    ES = p1 / mu1 + p2 / mu2
    ES2 = 2 * (p1 / mu1 ** 2 + p2 / mu2 ** 2)
    ES3 = 6 * (p1 / mu1 ** 3 + p2 / mu2 ** 3)
    m = _mg1_res_only(qsys_mg1(lambda_val, 1 / ES, np.sqrt(max(ES2 / ES ** 2 - 1, 0)), ES3=ES3))

    if nmax is None:
        nmax = max(1, int(np.ceil(np.log(1e-14) / np.log(1 / z1))))
    n = np.arange(int(nmax) + 1)
    P = C1 * z1 ** (-n.astype(float)) + C2 * z2 ** (-n.astype(float))

    result = dict(m)
    result['queueLengthDist'] = P
    result['roots'] = np.array([z1, z2])
    result['sojournRates'] = np.array([mua, mub])
    result['sojournWeights'] = np.array([pia, pib])
    result['waitingWeights'] = np.array([wa, wb])
    Wccdf = lambda t: 1.0 if t < 0 else float(wa * np.exp(-mua * t) + wb * np.exp(-mub * t))
    Tccdf = lambda t: 1.0 if t < 0 else float(pia * np.exp(-mua * t) + pib * np.exp(-mub * t))
    if tPoints is not None:
        result['tPoints'] = tPoints
        result['waitingTimeCdf'] = np.array([1 - Wccdf(t) for t in tPoints])
        result['sojournTimeCdf'] = np.array([1 - Tccdf(t) for t in tPoints])
    if pct is not None:
        result['percentiles'] = pct
        hi = 50 / min(mua, mub)
        result['waitingTimePercentile'] = np.array([ccdf_inverse(Wccdf, 1 - rr / 100, hi) for rr in pct])
        result['sojournTimePercentile'] = np.array([ccdf_inverse(Tccdf, 1 - rr / 100, hi) for rr in pct])
    result['analyzer'] = 'exact:M/H2/1'
    return result

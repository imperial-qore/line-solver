"""
M/G/1 Queue Scheduling Discipline Analysis.

Native Python implementations of analytical formulas for M/G/1 queues
with various scheduling disciplines including priority, SRPT, feedback, etc.

Key functions:
    qsys_mg1_prio: Non-preemptive (Head-of-Line) priority scheduling
    qsys_mg1_srpt: Shortest Remaining Processing Time scheduling
    qsys_mg1_fb: Foreground-Background (LAS) scheduling
    qsys_mg1_lrpt: Longest Remaining Processing Time scheduling
    qsys_mg1_psjf: Preemptive Shortest Job First
    qsys_mg1_setf: Shortest Elapsed Time First

References:
    Original MATLAB: matlab/src/api/qsys/qsys_mg1_*.m
    Wierman and Harchol-Balter, SIGMETRICS 2003
    Kleinrock, "Queueing Systems, Volume I: Theory", 1975
"""

import numpy as np
from typing import Tuple
from scipy.integrate import quad
from scipy.special import gammaln, gammainc, gammaincc
from line_solver.api.io.errors import LineNumericalError, LineNumericalValueError


def qsys_mg1_prio(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                  cs_vec: np.ndarray, ES3=None, return_res: bool = False):
    """
    Analyze M/G/1 queue with non-preemptive (Head-of-Line) priorities.

    Matches MATLAB qsys_mg1_prio.m exactly.

    Args:
        lambda_vec: Vector of arrival rates per priority class (class 1 = highest)
        mu_vec: Vector of service rates per priority class
        cs_vec: Vector of coefficients of variation per priority class
        ES3: per-class third moments of the service time; adds the per-class
            sojourn-time variances (Takagi) to res.
        return_res: return the MATLAB third output ``res`` as well; implied
            by ES3.

    Returns:
        Tuple of (W, rho), or (W, rho, res) with return_res/ES3:
            W: Vector of mean response times per priority class
            rho: System utilization (rhohat = Q/(1+Q) format)
            res: dict meanSojournTime, meanWaitingTime, meanQueueLength,
                utilization, varSojournTime (with ES3), analyzer
    """
    lambda_vec = np.asarray(lambda_vec, dtype=float).flatten()
    mu_vec = np.asarray(mu_vec, dtype=float).flatten()
    cs_vec = np.asarray(cs_vec, dtype=float).flatten()

    if not (len(lambda_vec) == len(mu_vec) == len(cs_vec)):
        raise ValueError("lambda, mu, and cs must have the same length")

    if np.any(lambda_vec <= 0) or np.any(mu_vec <= 0) or np.any(cs_vec <= 0):
        raise ValueError("lambda, mu, and cs must all be positive")

    rho_i = lambda_vec / mu_vec
    rho_total = np.sum(rho_i)

    if rho_total >= 1:
        raise LineNumericalValueError(f"System is unstable: utilization rho = {rho_total:.4g} >= 1", error_id='LINE:numerical:Instability')

    # B_0 = sum_i lambda_i * (1 + cs_i^2) / mu_i^2 / 2
    B_0 = np.sum(lambda_vec * (1 + cs_vec ** 2) / (mu_vec ** 2)) / 2

    K = len(lambda_vec)
    W_q = np.zeros(K)

    for k in range(K):
        rho_prev = np.sum(rho_i[:k]) if k > 0 else 0.0
        rho_curr = np.sum(rho_i[:k + 1])
        W_q[k] = B_0 / ((1 - rho_prev) * (1 - rho_curr))

    W = W_q + 1.0 / mu_vec

    Q = np.sum(lambda_vec * W)
    rho_hat = Q / (1 + Q)

    if not (return_res or ES3 is not None):
        return W, rho_hat
    res = {
        'meanSojournTime': W,
        'meanWaitingTime': W_q,
        'meanQueueLength': lambda_vec * W,
        'utilization': float(rho_total),
    }
    if ES3 is not None:
        ES3 = np.atleast_1d(np.asarray(ES3, dtype=float)).flatten()
        if len(ES3) != K:
            from line_solver.api.io.logging import line_error
            line_error('qsys_mg1_prio', 'ES3 must have one entry per class')
        ES2 = (1 + cs_vec ** 2) / mu_vec ** 2
        lES2 = np.sum(lambda_vec * ES2)
        lES3 = np.sum(lambda_vec * ES3)
        sig = np.concatenate([[0.0], np.cumsum(rho_i)])
        M2 = np.concatenate([[0.0], np.cumsum(lambda_vec * ES2)])
        V = np.zeros(K)
        for k in range(K):
            a = 1 - sig[k]
            b = 1 - sig[k + 1]
            V[k] = ((ES2[k] - 1 / mu_vec[k] ** 2) + lES3 / (3 * a ** 2 * b)
                    + lES2 * (2 * M2[k + 1] - lES2) / (4 * a ** 2 * b ** 2)
                    + lES2 * M2[k] / (2 * a ** 3 * b))
        res['varSojournTime'] = V
    res['analyzer'] = 'exact:M/G/1-prio-hol'
    return W, rho_hat, res


def qsys_mg1_srpt(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                  cs_vec: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Analyze M/G/1 queue with Shortest Remaining Processing Time (SRPT).

    SRPT is a size-based policy: it always serves the job with the smallest
    remaining processing time, preempting whenever a shorter job arrives. The
    class-conditional mean response time follows the Schrage-Miller formula
    (Bansal-Harchol-Balter, SIGMETRICS 2001, Sec. 4, Eqs (1)-(3), after
    Schrage-Miller 1966). For a job of size x:

        E[T(x)] = E[W(x)] + E[R(x)]
        E[W(x)] = lambda*(m2(x) + x^2*(1-F(x))) / (2*(1-rho(x))^2)
        E[R(x)] = integral_0^x dt/(1-rho(t))

    with f the mixture job-size density, F its CDF, rho(x)=lambda*int_0^x t f(t)dt
    and m2(x)=int_0^x t^2 f(t)dt. The per-class mean is
    E[T_r]=int_0^inf E[T(x)] f_r(x) dx; since E[T(x)] depends only on the job
    size (SRPT is size-based) this is exact. Integrals use cumulative
    trapezoidal quadrature on a common grid. Each class is matched to its
    (mean=1/mu, scv=cs^2): exponential for cs=1, a two-phase balanced
    hyperexponential for cs>1, and a Tijms Erlang-(k-1)/Erlang-k mixture for
    cs<1. The fully exponential case reproduces the exact M/M/1/SRPT result.

    Matches MATLAB qsys_mg1_srpt.m.

    Args:
        lambda_vec: Vector of arrival rates per class
        mu_vec: Vector of service rates per class
        cs_vec: Vector of coefficients of variation per class

    Returns:
        Tuple of (W, rho):
            W: Vector of mean response times per class (original class order)
            rho: System load measure Q/(1+Q) with Q = sum(lambda.*W)
    """
    lambda_vec = np.asarray(lambda_vec, dtype=float).flatten()
    mu_vec = np.asarray(mu_vec, dtype=float).flatten()
    cs_vec = np.asarray(cs_vec, dtype=float).flatten()

    if not (len(lambda_vec) == len(mu_vec) == len(cs_vec)):
        raise ValueError("lambda, mu, and cs must have the same length")

    if np.any(lambda_vec <= 0) or np.any(mu_vec <= 0) or np.any(cs_vec < 0):
        raise ValueError("lambda and mu must be positive, cs must be non-negative")

    K = len(lambda_vec)
    lambda_total = np.sum(lambda_vec)
    p = lambda_vec / lambda_total

    rho_util = np.sum(lambda_vec / mu_vec)
    if rho_util >= 1:
        raise LineNumericalValueError(f"System is unstable: utilization rho = {rho_util:.4g} >= 1", error_id='LINE:numerical:Instability')

    if np.any(cs_vec == 0):
        # A deterministic class puts an atom in the size law, which the grid
        # below cannot carry (the Tijms fit needs cs > 0, and the trapezoid
        # rule smears a jump of rho(x)). Use the exact quadrature over the
        # same two-moment laws plus the point mass, with rho-(x) and rho+(x)
        # at an atom (equal sizes served FCFS), as MATLAB does.
        W = _sizequad(lambda_vec, mu_vec, cs_vec, 'srpt')
        Q = np.sum(lambda_vec * W)
        return W, Q / (1 + Q)

    # Per-class job-size representations and phase-rate bounds
    fits = [_srpt_fit(mu_vec[r], cs_vec[r]) for r in range(K)]
    rate_min = min(f['rate_min'] for f in fits)
    rate_max = max(f['rate_max'] for f in fits)

    # Integration grid: 40 e-foldings of the slowest phase, at least 200
    # points per rate ratio to resolve the fastest phase.
    xmax = 40.0 / rate_min
    for f in fits:
        if f['type'] == 'erlmix':
            # An Erlang-k phase rate does not bound the law, whose mass sits
            # near k/rate: also cover k + 15 sqrt(k) phases, or the grid ends
            # before the mean once k > 40 (cs < 0.16 gave W ~ 0).
            xmax = max(xmax, (f['k'] + 15.0 * np.sqrt(f['k'])) / f['rate'])
    N = int(min(2_000_000, max(20000, np.ceil(200.0 * rate_max / rate_min))))
    x = np.linspace(0.0, xmax, N + 1)
    dx = x[1] - x[0]

    fmix = np.zeros(N + 1)
    fbar = np.zeros(N + 1)
    for r in range(K):
        fmix += p[r] * _srpt_pdf(fits[r], x)
        fbar += p[r] * _srpt_tail(fits[r], x)

    def _cumtrap(y):
        return np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * dx)])

    rho_x = lambda_total * _cumtrap(x * fmix)
    m2_x = _cumtrap(x * x * fmix)
    denom = np.maximum(1.0 - rho_x, 1e-12)

    wait = lambda_total * (m2_x + x * x * fbar) / (2.0 * denom ** 2)
    res = _cumtrap(1.0 / denom)
    ET = wait + res

    W = np.zeros(K)
    for r in range(K):
        integ = ET * _srpt_pdf(fits[r], x)
        W[r] = np.sum(0.5 * (integ[1:] + integ[:-1]) * dx)

    Q = np.sum(lambda_vec * W)
    rho_hat = Q / (1 + Q)

    return W, rho_hat


def _srpt_fit(mu, cs):
    """Match a job-size distribution to mean 1/mu and scv cs^2.

    Returns a dict with a type tag ('exp', 'h2', 'erlmix'), parameters, and
    the min/max phase rates used to size the integration grid.
    """
    mean_x = 1.0 / mu
    c2 = cs * cs
    if abs(c2 - 1.0) < 1e-9:
        return {'type': 'exp', 'rate': mu, 'rate_min': mu, 'rate_max': mu}
    if c2 > 1.0:
        pr = 0.5 * (1.0 + np.sqrt((c2 - 1.0) / (c2 + 1.0)))
        r1 = 2.0 * pr * mu
        r2 = 2.0 * (1.0 - pr) * mu
        return {'type': 'h2', 'p': pr, 'r1': r1, 'r2': r2,
                'rate_min': min(r1, r2), 'rate_max': max(r1, r2)}
    # c2 < 1: Tijms mixture of Erlang-(k-1) and Erlang-k with common rate
    k = int(np.ceil(1.0 / c2))
    pr = (1.0 / (1.0 + c2)) * (k * c2 - np.sqrt(k * (1.0 + c2) - k * k * c2))
    rate = (k - pr) / mean_x
    return {'type': 'erlmix', 'k': k, 'p': pr, 'rate': rate,
            'rate_min': rate, 'rate_max': rate}


def _srpt_pdf(fit, x):
    """Job-size probability density on the grid x."""
    t = fit['type']
    if t == 'exp':
        return fit['rate'] * np.exp(-fit['rate'] * x)
    if t == 'h2':
        return (fit['p'] * fit['r1'] * np.exp(-fit['r1'] * x)
                + (1.0 - fit['p']) * fit['r2'] * np.exp(-fit['r2'] * x))
    return (fit['p'] * _erlang_pdf(fit['k'] - 1, fit['rate'], x)
            + (1.0 - fit['p']) * _erlang_pdf(fit['k'], fit['rate'], x))


def _srpt_tail(fit, x):
    """Complementary CDF P(X > x) on the grid x."""
    t = fit['type']
    if t == 'exp':
        return np.exp(-fit['rate'] * x)
    if t == 'h2':
        return (fit['p'] * np.exp(-fit['r1'] * x)
                + (1.0 - fit['p']) * np.exp(-fit['r2'] * x))
    return (fit['p'] * _erlang_tail(fit['k'] - 1, fit['rate'], x)
            + (1.0 - fit['p']) * _erlang_tail(fit['k'], fit['rate'], x))


def _erlang_pdf(n, rate, x):
    """Erlang-n density in log space: f(x) = rate * Poisson(n-1; rate*x).
    n=0 is a point mass at 0 (density 0 for x>0)."""
    if n <= 0:
        return np.zeros_like(x)
    t = rate * x
    m = n - 1
    with np.errstate(divide='ignore', invalid='ignore'):
        logp = m * np.log(t) - t - gammaln(m + 1)
    logp = np.where(t > 0, logp, (0.0 if m == 0 else -np.inf))
    return rate * np.exp(logp)


def _erlang_tail(n, rate, x):
    """Erlang-n complementary CDF P(X>x) = sum_{j=0}^{n-1} Poisson(j; rate*x),
    computed in log space. n=0 tail is 0 for x>0."""
    if n <= 0:
        return np.zeros_like(x)
    t = rate * x
    y = np.zeros_like(x)
    for j in range(n):
        with np.errstate(divide='ignore', invalid='ignore'):
            logp = j * np.log(t) - t - gammaln(j + 1)
        logp = np.where(t > 0, logp, (0.0 if j == 0 else -np.inf))
        y = y + np.exp(logp)
    return y


_GL20_X = np.array([0.07652652113349734, 0.22778585114164507, 0.37370608871541955,
                    0.5108670019508271, 0.636053680726515, 0.7463319064601508,
                    0.8391169718222188, 0.912234428251326, 0.9639719272779138,
                    0.993128599185095])
_GL20_W = np.array([0.15275338713072628, 0.14917298647260424, 0.1420961093183824,
                    0.1316886384491769, 0.1181945319615186, 0.1019301198172407,
                    0.08327674157670471, 0.06267204833410879, 0.040601429800386446,
                    0.017614007139150893])


def _sizefit(mu, cs):
    """Two-moment fit of one class size law as rows (w, n, a): Erlang(n, rate a)
    with weight w, or n = 0 for a point mass at a. Same family as _srpt_fit
    (exp, balanced H2, Tijms Erlang mixture) plus the point mass at cs = 0."""
    c2 = cs * cs
    m = 1.0 / mu
    if cs == 0:
        return [(1.0, 0, m)]
    if abs(c2 - 1.0) < 1e-9:
        return [(1.0, 1, mu)]
    if c2 > 1.0:
        p = 0.5 * (1.0 + np.sqrt((c2 - 1.0) / (c2 + 1.0)))
        return [(p, 1, 2.0 * p * mu), (1.0 - p, 1, 2.0 * (1.0 - p) * mu)]
    k = int(np.ceil(1.0 / c2))
    p = (1.0 / (1.0 + c2)) * (k * c2 - np.sqrt(k * (1.0 + c2) - k * k * c2))
    a = (k - p) / m
    if p > 0:
        return [(p, k - 1, a), (1.0 - p, k, a)]
    return [(1.0, k, a)]


def _sizequad_response(mode, comps, x, grid=None):
    """E[T(x)] under FB, PSJF or SRPT for the lambda-weighted components comps.
    SRPT needs the residence-integral grid of _sizequad_resgrid."""
    x = np.asarray(x, dtype=float)
    I0 = np.zeros_like(x); I1 = np.zeros_like(x)
    M1m = np.zeros_like(x); M1p = np.zeros_like(x); M2p = np.zeros_like(x)
    Tl = np.zeros_like(x)
    W0 = 0.0  # lambda E[S^2] / 2, the mean residual work (SJF)
    for lw, n, a in comps:
        if n == 0:
            t = np.minimum(x, a)
            I0 += lw * t
            I1 += lw * t * t / 2.0
            M1m += lw * a * (a < x)
            M1p += lw * a * (a <= x)
            M2p += lw * a * a * (a <= x)
            Tl += lw * (a > x)
            W0 += lw * a * a / 2.0
        else:
            z = a * x
            Q = gammaincc(n, z)
            p1 = gammainc(n + 1, z)
            p2 = gammainc(n + 2, z)
            I0 += lw * (x * Q + n / a * p1)
            I1 += lw * (x * x / 2.0 * Q + n * (n + 1) / (2.0 * a * a) * p2)
            M1m += lw * n / a * p1
            M1p += lw * n / a * p1
            M2p += lw * n * (n + 1) / (a * a) * p2
            Tl += lw * Q
            W0 += lw * n * (n + 1) / (2.0 * a * a)
    if mode == 'fb':
        return I1 / (1.0 - I0) ** 2 + x / (1.0 - I0)
    if mode == 'sjf':
        return W0 / ((1.0 - M1m) * (1.0 - M1p))
    if mode == 'sjfx':
        return x * W0 / ((1.0 - M1m) * (1.0 - M1p))
    if mode == 'srpt':
        return ((M2p + x * x * Tl) / (2.0 * (1.0 - M1m) * (1.0 - M1p))
                + _sizequad_residence(comps, grid, x))
    return x / (1.0 - M1m) + M2p / (2.0 * (1.0 - M1m) * (1.0 - M1p))


def _sizequad_rhominus(comps, t):
    """rho-(t) = lambda E[S; S < t] for the lambda-weighted components."""
    t = np.asarray(t, dtype=float)
    r = np.zeros_like(t)
    for lw, n, a in comps:
        if n == 0:
            r += lw * a * (a < t)
        else:
            r += lw * n / a * gammainc(n + 1, a * t)
    return r


def _sizequad_gl(u, v):
    """20-point Gauss-Legendre nodes and weights on [u, v] (u, v arrays)."""
    hw = (v - u)[:, None] / 2.0
    ctr = (u + v)[:, None] / 2.0
    xs = np.hstack([ctr - hw * _GL20_X, ctr + hw * _GL20_X])
    ws = np.hstack([hw * _GL20_W, hw * _GL20_W])
    return xs, ws


def _sizequad_resgrid(comps):
    """Panels for the SRPT residence integral R(x) = int_0^x dt/(1-rho-(t)):
    breakpoints at every atom and Erlang window edge, panels no wider than the
    smallest standard deviation of the Erlang components active there (one
    panel where none is, rho- being constant between atoms), up to the largest
    window edge or atom. Returns the panel edges P and R at each edge."""
    bp = [0.0]
    erl = []
    for _, n, a in comps:
        if n == 0:
            bp.append(a)
        else:
            l, h, sd = _sizequad_window(n, a)
            erl.append((l, h, sd))
            bp.extend([l, h])
    bp = np.unique(bp)
    P = [bp[0]]
    for u, v in zip(bp[:-1], bp[1:]):
        act = [sd for l, h, sd in erl if l < v and h > u]
        npan = max(1, int(np.ceil((v - u) / min(act)))) if act else 1
        P.extend(list(u + (v - u) * np.arange(1, npan + 1) / npan))
    P = np.array(P)
    xs, ws = _sizequad_gl(P[:-1], P[1:])
    seg = np.sum(ws / (1.0 - _sizequad_rhominus(comps, xs)), axis=1)
    C = np.concatenate([[0.0], np.cumsum(seg)])
    return P, C


def _sizequad_residence(comps, grid, x):
    """R(x) = int_0^x dt/(1-rho-(t)) from the panel grid: the cumulative value at
    the start of the panel holding x plus a Gauss-Legendre rule up to x."""
    P, C = grid
    x = np.atleast_1d(np.asarray(x, dtype=float))
    i = np.clip(np.searchsorted(P, x, side='left') - 1, 0, len(P) - 2)
    xs, ws = _sizequad_gl(P[i], x)
    R = C[i] + np.sum(ws / (1.0 - _sizequad_rhominus(comps, xs)), axis=1)
    return np.where(x > 0, R, 0.0)


def _sizequad_window(n, a):
    sd = np.sqrt(n) / a
    mn = n / a
    return max(0.0, mn - 15.0 * sd), mn + 15.0 * sd + 40.0 / a, sd


def _sizequad_outer(mode, comps, n, a, grid=None):
    """Integral of E[T(x)] against the Erlang(n, a) density: composite 20-point
    Gauss-Legendre on panels no wider than the smallest component standard
    deviation active on the segment."""
    lo, hi, _ = _sizequad_window(n, a)
    bp = [lo, hi]
    erl = []
    for _, nc, ac in comps:
        if nc == 0:
            if lo < ac < hi:
                bp.append(ac)
        else:
            l, h, sd = _sizequad_window(nc, ac)
            erl.append((l, h, sd))
            if lo < l < hi:
                bp.append(l)
            if lo < h < hi:
                bp.append(h)
    bp = np.unique(bp)
    lg = gammaln(n)
    W = 0.0
    for u, v in zip(bp[:-1], bp[1:]):
        sc = min(sd for l, h, sd in erl if l < v and h > u)
        npan = max(1, int(np.ceil((v - u) / sc)))
        h = (v - u) / npan
        hw = h / 2.0
        ctr = u + (np.arange(npan)[:, None] + 0.5) * h
        xs = np.hstack([ctr - hw * _GL20_X, ctr + hw * _GL20_X]).ravel()
        ws = np.tile(np.concatenate([_GL20_W, _GL20_W]) * hw, (npan, 1)).ravel()
        f = a * np.exp((n - 1) * np.log(a * xs) - a * xs - lg)
        W += np.sum(ws * _sizequad_response(mode, comps, xs, grid) * f)
    return W


def _sizequad(lambda_arr, mu_arr, cs_arr, mode):
    """Per-class mean response time of M/G/1 under FB ('fb'), PSJF ('psjf') or
    SRPT ('srpt') for general job sizes; 'sjf' gives the non-preemptive SJF mean
    WAITING time (Phipps) and 'sjfx' the size-weighted E[S Wq(S)] that its
    conservation residual needs. Port of MATLAB private/qsys_mg1_sizequad.m: exact
    for the two-moment size law of _sizefit, with closed-form inner truncated
    moments (regularized incomplete gamma) and Gauss-Legendre outer integrals.
    PSJF uses left/right limits rho-(x), rho+(x) so that a point mass is served
    as a preemptive priority class (FCFS among equal sizes). SRPT is the
    Schrage-Miller form with the same limits,
    E[T(x)] = lambda E[min(S,x)^2]/(2(1-rho-(x))(1-rho+(x))) + int_0^x dt/(1-rho-(t)),
    the residence integral by Gauss-Legendre panels (_sizequad_resgrid). SJF is
    Wq(x) = lambda E[S^2]/(2(1-rho-(x))(1-rho+(x))): at an atom the jobs of that
    size form a non-preemptive priority class served FCFS (Cobham), elsewhere it
    is Phipps' (1-rho(x))^2 form."""
    K = len(lambda_arr)
    fits = [_sizefit(float(mu_arr[i]), float(cs_arr[i])) for i in range(K)]
    comps = [(float(lambda_arr[i]) * w, n, a) for i in range(K) for (w, n, a) in fits[i]]
    grid = _sizequad_resgrid(comps) if mode == 'srpt' else None
    W = np.zeros(K)
    for i in range(K):
        for w, n, a in fits[i]:
            if n == 0:
                Wc = float(_sizequad_response(mode, comps, np.array([a]), grid)[0])
            else:
                Wc = _sizequad_outer(mode, comps, n, a, grid)
            W[i] += w * Wc
    return W


def qsys_mg1_fb(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                cs_vec: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Analyze M/G/1 queue with Foreground-Background (FB/LAS) scheduling.

    Matches MATLAB qsys_mg1_fb.m:
    - Exponential case: numerical integration of E[T(x)] * f_k(x)
    - General case: exact integration over the two-moment fit of each class
      size law (_sizequad)

    Args:
        lambda_vec: Vector of arrival rates per class
        mu_vec: Vector of service rates per class
        cs_vec: Vector of coefficients of variation per class

    Returns:
        Tuple of (W, rho):
            W: Vector of mean response times per class
            rho: System utilization (rhohat format)
    """
    lambda_vec = np.asarray(lambda_vec, dtype=float).flatten()
    mu_vec = np.asarray(mu_vec, dtype=float).flatten()
    cs_vec = np.asarray(cs_vec, dtype=float).flatten()

    if not (len(lambda_vec) == len(mu_vec) == len(cs_vec)):
        raise ValueError("lambda, mu, and cs must have the same length")

    if np.any(lambda_vec <= 0) or np.any(mu_vec <= 0) or np.any(cs_vec < 0):
        raise ValueError("lambda and mu must be positive, cs must be non-negative")

    K = len(lambda_vec)
    rho_total = np.sum(lambda_vec / mu_vec)

    if rho_total >= 1:
        raise LineNumericalValueError(f"System is unstable: utilization rho = {rho_total:.4g} >= 1", error_id='LINE:numerical:Instability')

    if np.all(np.abs(cs_vec - 1) < 1e-6):
        W = _fb_exp(lambda_vec, mu_vec)
    else:
        W = _fb_general(lambda_vec, mu_vec, cs_vec)

    Q = np.sum(lambda_vec * W)
    rho_hat = Q / (1 + Q)

    return W, rho_hat


def _compute_fb_response(x, lambda_arr, mu_arr, p, lambda_total):
    """Compute FB/LAS response time E[T(x)] for a job of size x.
    Matches MATLAB compute_fb_response."""
    K = len(lambda_arr)

    # rho_x = lambda * integral_0^x F_bar(t) dt
    rho_x = 0.0
    for i in range(K):
        mu_i = mu_arr[i]
        int_Fbar = (1 - np.exp(-mu_i * x)) / mu_i
        rho_x += p[i] * lambda_total * int_Fbar

    # numerator = lambda * integral_0^x t * F_bar(t) dt
    numerator = 0.0
    for i in range(K):
        mu_i = mu_arr[i]
        int_tFbar = (1 - np.exp(-mu_i * x) * (1 + mu_i * x)) / mu_i**2
        numerator += p[i] * lambda_total * int_tFbar

    if rho_x >= 1:
        return np.inf

    return numerator / (1 - rho_x)**2 + x / (1 - rho_x)


def _fb_exp(lambda_arr, mu_arr):
    """FB for exponential service - numerical integration.
    Matches MATLAB qsys_mg1_fb_exp."""
    K = len(lambda_arr)
    lambda_total = np.sum(lambda_arr)
    p = lambda_arr / lambda_total

    W = np.zeros(K)
    for k in range(K):
        mu_k = mu_arr[k]
        x_max = 20 / mu_k

        def integrand(x):
            T = _compute_fb_response(x, lambda_arr, mu_arr, p, lambda_total)
            f_k = mu_k * np.exp(-mu_k * x)
            return T * f_k

        W[k], _ = quad(integrand, 0, x_max, limit=200, epsrel=1e-8, epsabs=1e-10)

    return W


def _fb_general(lambda_arr, mu_arr, cs_arr):
    """FB for general service: exact over the two-moment size fit.
    Matches MATLAB qsys_mg1_fb_general (private/qsys_mg1_sizequad)."""
    return _sizequad(lambda_arr, mu_arr, cs_arr, 'fb')


def qsys_mg1_lrpt(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                  cs_vec: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Analyze M/G/1 queue with Longest Remaining Processing Time (LRPT).

    Matches MATLAB qsys_mg1_lrpt.m: the exact closed form for any size law,
    E[T_k] = E[S_k]/(1-rho) + lambda*E[X^2]/(2*(1-rho)^2), never below FCFS.

    Args:
        lambda_vec: Vector of arrival rates per class
        mu_vec: Vector of service rates per class
        cs_vec: Vector of coefficients of variation per class

    Returns:
        Tuple of (W, rho):
            W: Vector of mean response times per class
            rho: System utilization (rhohat format)
    """
    lambda_vec = np.asarray(lambda_vec, dtype=float).flatten()
    mu_vec = np.asarray(mu_vec, dtype=float).flatten()
    cs_vec = np.asarray(cs_vec, dtype=float).flatten()

    if not (len(lambda_vec) == len(mu_vec) == len(cs_vec)):
        raise ValueError("lambda, mu, and cs must have the same length")

    if np.any(lambda_vec <= 0) or np.any(mu_vec <= 0) or np.any(cs_vec < 0):
        raise ValueError("lambda and mu must be positive, cs must be non-negative")

    K = len(lambda_vec)
    rho_total = np.sum(lambda_vec / mu_vec)

    if rho_total >= 1:
        raise LineNumericalValueError(f"System is unstable: utilization rho = {rho_total:.4g} >= 1", error_id='LINE:numerical:Instability')

    lambda_total = np.sum(lambda_vec)
    E_X2 = np.sum((lambda_vec / lambda_total) * (1.0 + cs_vec ** 2) / mu_vec ** 2)
    W = (1.0 / mu_vec) / (1.0 - rho_total) + lambda_total * E_X2 / (2.0 * (1.0 - rho_total) ** 2)

    Q = np.sum(lambda_vec * W)
    rho_hat = Q / (1 + Q)

    return W, rho_hat


def qsys_mg1_psjf(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                  cs_vec: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Analyze M/G/1 queue with Preemptive Shortest Job First (PSJF).

    Matches MATLAB qsys_mg1_psjf.m:
    - Exponential case: numerical integration of E[T(x)] * f_k(x)
    - General case: exact integration over the two-moment fit of each class
      size law (_sizequad)

    Args:
        lambda_vec: Vector of arrival rates per class
        mu_vec: Vector of service rates per class
        cs_vec: Vector of coefficients of variation per class

    Returns:
        Tuple of (W, rho):
            W: Vector of mean response times per class
            rho: System utilization (rhohat format)
    """
    lambda_vec = np.asarray(lambda_vec, dtype=float).flatten()
    mu_vec = np.asarray(mu_vec, dtype=float).flatten()
    cs_vec = np.asarray(cs_vec, dtype=float).flatten()

    if not (len(lambda_vec) == len(mu_vec) == len(cs_vec)):
        raise ValueError("lambda, mu, and cs must have the same length")

    if np.any(lambda_vec <= 0) or np.any(mu_vec <= 0) or np.any(cs_vec < 0):
        raise ValueError("lambda and mu must be positive, cs must be non-negative")

    K = len(lambda_vec)
    rho_total = np.sum(lambda_vec / mu_vec)

    if rho_total >= 1:
        raise LineNumericalValueError(f"System is unstable: utilization rho = {rho_total:.4g} >= 1", error_id='LINE:numerical:Instability')

    if np.all(np.abs(cs_vec - 1) < 1e-6):
        W = _psjf_exp(lambda_vec, mu_vec)
    else:
        W = _psjf_general(lambda_vec, mu_vec, cs_vec)

    Q = np.sum(lambda_vec * W)
    rho_hat = Q / (1 + Q)

    return W, rho_hat


def _compute_psjf_response(x, lambda_arr, mu_arr, p, lambda_total):
    """Compute PSJF response time E[T(x)] for a job of size x.
    Matches MATLAB compute_psjf_response."""
    K = len(lambda_arr)

    # Truncated first moment: integral_0^x t * f(t) dt
    m1_x = 0.0
    for i in range(K):
        mu_i = mu_arr[i]
        int_t = 1.0 / mu_i - (1.0 / mu_i + x) * np.exp(-mu_i * x)
        m1_x += p[i] * int_t

    rho_x = lambda_total * m1_x

    # Truncated second moment: integral_0^x t^2 * f(t) dt
    m2_x = 0.0
    for i in range(K):
        mu_i = mu_arr[i]
        int_t2 = 2.0 / mu_i**2 - (2.0 / mu_i**2 + 2.0 * x / mu_i + x**2) * np.exp(-mu_i * x)
        m2_x += p[i] * int_t2

    m2_x_scaled = lambda_total * m2_x

    if rho_x >= 1:
        return np.inf

    return x / (1 - rho_x) + m2_x_scaled / (2 * (1 - rho_x)**2)


def _psjf_exp(lambda_arr, mu_arr):
    """PSJF for exponential service - numerical integration.
    Matches MATLAB qsys_mg1_psjf_exp."""
    K = len(lambda_arr)
    lambda_total = np.sum(lambda_arr)
    p = lambda_arr / lambda_total

    W = np.zeros(K)
    for k in range(K):
        mu_k = mu_arr[k]
        x_max = 20 / mu_k

        def integrand(x):
            T = _compute_psjf_response(x, lambda_arr, mu_arr, p, lambda_total)
            f_k = mu_k * np.exp(-mu_k * x)
            return T * f_k

        W[k], _ = quad(integrand, 0, x_max, limit=200, epsrel=1e-8, epsabs=1e-10)

    return W


def _psjf_general(lambda_arr, mu_arr, cs_arr):
    """PSJF for general service: exact over the two-moment size fit.
    Matches MATLAB qsys_mg1_psjf_general (private/qsys_mg1_sizequad)."""
    return _sizequad(lambda_arr, mu_arr, cs_arr, 'psjf')


def qsys_mg1_setf(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                  cs_vec: np.ndarray) -> Tuple[np.ndarray, float]:
    """
    Analyze M/G/1 queue with Shortest Elapsed Time First (SETF).

    Matches MATLAB qsys_mg1_setf.m. SETF never interrupts service, so every
    waiting job has attained service 0 and the ranking reduces to arrival
    order: SETF is FCFS, and W_k = lambda*E[X^2]/(2*(1-rho)) + E[S_k] exactly
    for any size law (Pollaczek-Khinchine).

    Args:
        lambda_vec: Vector of arrival rates per class
        mu_vec: Vector of service rates per class
        cs_vec: Vector of coefficients of variation per class

    Returns:
        Tuple of (W, rho):
            W: Vector of mean response times per class
            rho: System utilization (rhohat format)
    """
    lambda_vec = np.asarray(lambda_vec, dtype=float).flatten()
    mu_vec = np.asarray(mu_vec, dtype=float).flatten()
    cs_vec = np.asarray(cs_vec, dtype=float).flatten()

    if not (len(lambda_vec) == len(mu_vec) == len(cs_vec)):
        raise ValueError("lambda, mu, and cs must have the same length")

    if np.any(lambda_vec <= 0) or np.any(mu_vec <= 0) or np.any(cs_vec < 0):
        raise ValueError("lambda and mu must be positive, cs must be non-negative")

    K = len(lambda_vec)
    rho_i = lambda_vec / mu_vec
    rho_total = np.sum(rho_i)

    if rho_total >= 1:
        raise LineNumericalValueError(f"System is unstable: utilization rho = {rho_total:.4g} >= 1", error_id='LINE:numerical:Instability')

    lambda_total = np.sum(lambda_vec)
    E_X2 = np.sum((lambda_vec / lambda_total) * (1.0 + cs_vec ** 2) / mu_vec ** 2)
    W = lambda_total * E_X2 / (2.0 * (1.0 - rho_total)) + 1.0 / mu_vec

    Q = np.sum(lambda_vec * W)
    rho_hat = Q / (1 + Q)

    return W, rho_hat


def qsys_mm1_dps(lambda_vec: np.ndarray, mu_vec: np.ndarray,
                 w_vec: np.ndarray, tol: float = 1e-10,
                 max_cutoff: int = 2048) -> Tuple[np.ndarray, float]:
    """
    Numerically exact M/M/1 Discriminatory Processor Sharing (DPS) queue.

    Solves the multiclass DPS continuous-time Markov chain on the per-class
    population vector (n_1..n_K): arrivals lambda_k, class-k service completion
    rate mu_k * n_k * w_k / sum_j n_j * w_j. The state space is truncated at a
    total population level chosen from the geometric tail bound (the total-count
    process is stochastically dominated by the M/M/1 with rate min_k mu_k), and
    the truncation level is doubled until the mean queue lengths are stable to
    the requested tolerance -- so the result is exact to solver precision and
    conserves the M/M/1 total for equal service rates by construction.

    Args:
        lambda_vec: Per-class Poisson arrival rates (K,)
        mu_vec: Per-class exponential service rates (K,)
        w_vec: Per-class DPS weights (K,), positive
        tol: Convergence tolerance on the per-class mean counts
        max_cutoff: Hard bound on the total-population truncation level

    Returns:
        Tuple of (T, rho): per-class mean response times (K,) via Little's law,
        and the total utilization sum_k lambda_k/mu_k.
    """
    from itertools import product as _prod
    import scipy.sparse as _sp
    import scipy.sparse.linalg as _spla

    lam = np.asarray(lambda_vec, dtype=float).ravel()
    mu = np.asarray(mu_vec, dtype=float).ravel()
    w = np.asarray(w_vec, dtype=float).ravel()
    K = len(lam)
    if not (len(mu) == K and len(w) == K):
        raise ValueError("lambda, mu, w must have the same length")
    if np.any(lam <= 0) or np.any(mu <= 0) or np.any(w <= 0):
        raise ValueError("lambda, mu, w must all be positive")
    rho = float(np.sum(lam / mu))
    if rho >= 1:
        raise LineNumericalValueError("System is unstable: utilization rho = %.4g >= 1" % rho, error_id='LINE:numerical:Instability')

    def _solve(N):
        # enumerate states with total population <= N
        states = [s for s in _prod(range(N + 1), repeat=K) if sum(s) <= N]
        idx = {s: i for i, s in enumerate(states)}
        n = len(states)
        rows, cols, vals = [], [], []
        for s in states:
            i = idx[s]
            tot = sum(s)
            out = 0.0
            # arrivals
            if tot < N:
                for k in range(K):
                    s2 = list(s); s2[k] += 1
                    j = idx[tuple(s2)]
                    rows.append(i); cols.append(j); vals.append(lam[k])
                    out += lam[k]
            # departures (DPS capacity split)
            if tot > 0:
                denom = sum(s[k] * w[k] for k in range(K))
                for k in range(K):
                    if s[k] > 0:
                        r = mu[k] * s[k] * w[k] / denom
                        s2 = list(s); s2[k] -= 1
                        j = idx[tuple(s2)]
                        rows.append(i); cols.append(j); vals.append(r)
                        out += r
            rows.append(i); cols.append(i); vals.append(-out)
        Q = _sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
        # stationary distribution: solve pi Q = 0, sum pi = 1
        A = Q.T.tolil()
        A[0, :] = 1.0
        b = np.zeros(n); b[0] = 1.0
        pi = _spla.spsolve(A.tocsr(), b)
        EN = np.zeros(K)
        for s in states:
            p = pi[idx[s]]
            for k in range(K):
                EN[k] += p * s[k]
        return EN

    # adaptive truncation: start from a tail-bound estimate, double until stable
    N = max(16, int(np.ceil(np.log(tol) / np.log(rho))) if rho > 0 else 16)
    N = min(N, max_cutoff)
    EN_prev = _solve(N)
    while N < max_cutoff:
        N2 = min(2 * N, max_cutoff)
        EN = _solve(N2)
        if np.max(np.abs(EN - EN_prev)) < tol:
            EN_prev = EN
            break
        EN_prev, N = EN, N2
        if N2 == max_cutoff:
            break
    T = EN_prev / lam
    return T, rho


__all__ = [
    'qsys_mg1_prio',
    'qsys_mg1_srpt',
    'qsys_mg1_fb',
    'qsys_mg1_lrpt',
    'qsys_mg1_psjf',
    'qsys_mg1_setf',
    'qsys_mm1_dps',
]

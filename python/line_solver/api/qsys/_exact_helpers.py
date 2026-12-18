"""
Shared helpers of the exact single-queue models (qsys_mm1/mmk/mmck/gm1 res
fields, qsys_mmckk, qsys_gimc, qsys_mer1, qsys_mh21, ...).

These are the private subfunctions that the MATLAB files repeat locally
(ccdf_inverse, nchoosek_r, the Erlang-mixture waiting and sojourn ccdfs of
the M/M/c/K and M/M/c/K/K queues, option parsing of percentiles).
"""

import math

import numpy as np
from scipy.special import gammaln, gammainc, gammaincc

from line_solver.api.io.logging import line_error


def ccdf_inverse(ccdf, target, hi):
    """Smallest x >= 0 with ccdf(x) <= target, by bisection on a monotone ccdf."""
    if ccdf(0.0) <= target:
        return 0.0
    lo = 0.0
    while ccdf(hi) > target:
        hi = 2.0 * hi
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if ccdf(mid) > target:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-12 * max(1.0, hi):
            break
    return (lo + hi) / 2.0


def _binom_row(n):
    """The row C(n, 0..n) by C(n,k) = C(n,k-1)(n-k+1)/k, each entry rounded to
    the integer it is while that integer is exact in double, as nchoosek_r
    rounds. While C(n,k-1)(n-k+1) < 2^53 every step is exact, so this is the
    integer row without a gammaln triple per entry. MATLAB binomRow."""
    c = [1.0] * (n + 1)
    for k in range(1, n + 1):
        v = c[k - 1] * (n - k + 1) / k
        c[k] = float(round(v)) if v < 4503599627370496.0 else v
    return c


def nchoosek_r(n, k):
    """Binomial coefficient via gammaln, rounded to an integer while exact."""
    # For integer 0 <= k <= n <= 30 the coefficient is below 1.6e8, where the
    # rounded gammaln value is the exact binomial (checked over every pair), so
    # math.comb returns the same float without three gammaln calls. qsys_mg1kk
    # calls this O(K^3) times per solve.
    if 0 <= k <= n <= 30 and n == int(n) and k == int(k):
        return float(math.comb(int(n), int(k)))
    v = float(np.exp(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)))
    if v < 2.0 ** 52:
        v = float(round(v))
    return v


def as_row(x):
    """Flatten an option value to a 1-D float array, or None when empty."""
    if x is None:
        return None
    a = np.atleast_1d(np.asarray(x, dtype=float)).flatten()
    return a if a.size > 0 else None


def check_percentiles(caller, pct):
    """Validate percentiles in (0, 100), as the MATLAB parse_opts do."""
    pct = as_row(pct)
    if pct is not None and np.any((pct <= 0) | (pct >= 100)):
        line_error(caller, 'percentiles must lie in (0, 100)')
    return pct


def erlmix_wait_ccdf(t, Piw, m, theta):
    """P(W > t) for W a mixture with weights Piw of Erlang(m, theta) laws."""
    if t < 0:
        return 1.0
    if len(m) == 0:
        return 0.0
    return float(np.sum(Piw * gammaincc(m, theta * t)))


def erlmix_sojourn_ccdf(t, Pi, Piw, m, theta, mu, c):
    """P(T > t), T = W + S, S ~ Exp(mu), W the Erlang mixture above.

    For c = 1 the waiting phases share the service rate, so T is
    Erlang(m+1, mu); otherwise
    P(Erl(m,theta) + Exp(mu) > t) = Q(m-1; theta t)
      + e^{-mu t} (theta/(theta-mu))^m P(Erl(m, theta-mu) <= t).
    """
    if t < 0:
        return 1.0
    v = float(np.sum(Pi[:min(c, len(Pi))])) * np.exp(-mu * t)
    if len(m) == 0:
        return float(v)
    if c == 1:
        v = v + float(np.sum(Piw * gammaincc(m + 1, mu * t)))
    else:
        d = theta - mu
        lower = gammainc(m, d * t)
        cross = np.zeros(len(m))
        pos = lower > 0
        cross[pos] = np.exp(m[pos] * np.log(theta / d) - mu * t + np.log(lower[pos]))
        v = v + float(np.sum(Piw * (gammaincc(m, theta * t) + cross)))
    return float(v)


def exp2_sojourn_ccdf(t, C, theta, mu):
    """P(T > t) for T = W + S, P(W > t) = C e^{-theta t}, S ~ Exp(mu)."""
    if t < 0:
        return 1.0
    if abs(theta - mu) > 1e-12 * mu:
        G = C * mu / (mu - theta)
        return float((1 - G) * np.exp(-mu * t) + G * np.exp(-theta * t))
    return float((1 + C * mu * t) * np.exp(-mu * t))


def is_distribution(x):
    """True for a LINE distribution object (has getMean and evalLST)."""
    return hasattr(x, 'getMean') and hasattr(x, 'evalLST')

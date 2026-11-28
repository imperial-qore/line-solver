"""
Fitting a nonstationary Poisson process from ONE observed sequence of arrivals.

Native Python twin of matlab/src/api/infer/infer_nhpp_leemis.m and
infer_nhpp_powerlaw.m, implementing the single-path estimators of
B. L. Nelson, L. M. Leemis (2020), The ease of fitting but futility of testing a
nonstationary Poisson process from one sample path, Proc. Winter Simulation
Conference, 266-276: the step-function estimator with its pointwise interval,
the piecewise-linear estimator of Leemis (1991), and the power-law maximum
likelihood fit with its observed-information Wald intervals.
"""

from math import log, sqrt
from typing import Any, Dict, Optional, Sequence

import numpy as np

from ..sim.dist import norminv


def _nhpp_knots(times: Sequence[float], T: float) -> np.ndarray:
    """The knots [0, sorted times, T], checked to be strictly increasing."""
    if not (np.isscalar(T) and np.isfinite(T) and T > 0):
        raise ValueError('The horizon T must be a positive finite scalar.')
    t = np.sort(np.asarray(times, dtype=float).ravel())
    if t.size == 0:
        raise ValueError('At least one arrival is needed to estimate the rate.')
    if t[0] <= 0 or t[-1] > T:
        raise ValueError('The arrival times must lie in (0,T].')
    knots = np.concatenate([[0.0], t, [float(T)]])
    if np.any(np.diff(knots) <= 0):
        raise ValueError('The arrival times must be distinct and strictly below T: a tie '
                         'gives the piecewise-linear estimator a jump that no finite rate '
                         'carries.')
    return knots


def infer_nhpp_leemis(times: Sequence[float], T: float, tq: Optional[Sequence[float]] = None,
                      alpha: float = 0.05) -> Dict[str, Any]:
    """
    Nonparametric integrated-rate estimate of an NHPP from one sample path.

    TWO ESTIMATORS. The step-function estimator ``Lambdabar(t)`` counts the
    arrivals in ``(0,t]``. It is unbiased for ``Lambda(t)`` and, a Poisson count
    having its mean as variance, carries the approximate pointwise interval
    ``Lambdabar(t) -/+ z_{alpha/2} sqrt(Lambdabar(t))``, whose width grows with
    t: from one path the count by time t is the only information about
    ``Lambda(t)``, so the estimate is NOT consistent as T grows. For simulation
    the piecewise-linear estimator of Leemis (1991) interpolates it,
    ``Lambdahat(t) = iN/(N+1) + N(t-T_i)/((N+1)(T_{i+1}-T_i))`` on
    ``T_i < t <= T_{i+1}`` with ``T_0 = 0`` and ``T_{N+1} = T``. Its derivative
    is a piecewise-constant rate on each gap, which is exactly an NHPP schedule
    (see ``NHPP.fit``).

    Args:
        times: distinct arrival epochs in (0, T]
        T: the observation horizon
        tq: query points in [0, T] (default: the knots [0, times, T])
        alpha: significance level of the pointwise interval

    Returns:
        Dict with ``n``, ``T``, ``knots``, ``knotValues``, ``rates``, ``tq``,
        ``cumRate`` (Lambdahat at tq), ``step`` (Lambdabar at tq), ``lower`` and
        ``upper``.
    """
    knots = _nhpp_knots(times, T)
    n = knots.size - 2
    if not 0.0 < alpha < 1.0:
        raise ValueError('alpha must lie in (0,1).')
    knot_values = np.concatenate([np.arange(n + 1) * n / (n + 1.0), [float(n)]])
    rates = n / ((n + 1.0) * np.diff(knots))
    if tq is None:
        q = knots.copy()
    else:
        q = np.asarray(tq, dtype=float).ravel()
        if np.any(q < 0) or np.any(q > T):
            raise ValueError('The query points must lie in [0,T].')
    # Bin index of each query point, with q == T in the last (right-closed) bin.
    idx = np.clip(np.searchsorted(knots, q, side='right') - 1, 0, n)
    cum = knot_values[idx] + rates[idx] * (q - knots[idx])
    arrivals = knots[1:-1]
    step = np.searchsorted(arrivals, q, side='right').astype(float)
    z = norminv(1.0 - alpha / 2.0)
    half = z * np.sqrt(step)
    return {'n': int(n), 'T': float(T), 'knots': knots, 'knotValues': knot_values,
            'rates': rates, 'tq': q, 'cumRate': cum, 'step': step,
            'lower': np.maximum(step - half, 0.0), 'upper': step + half}


def infer_nhpp_powerlaw(times: Sequence[float], T: float, alpha: float = 0.05) -> Dict[str, Any]:
    """
    Maximum likelihood power-law NHPP fit from one sample path.

    Fits ``Lambda(t) = (a t)^b``. The log-likelihood
    ``ln L = sum_i ln lambda(T_i) - Lambda(T)`` has the closed-form maximiser
    ``b = N/(N ln T - sum ln T_i)``, ``a = N^(1/b)/T``, and the inverse of the
    observed information matrix (the negated Hessian at the MLE) gives the Wald
    intervals ``est -/+ z_{alpha/2} se``.

    Args:
        times: arrival epochs in (0, T]
        T: the observation horizon
        alpha: significance level of the Wald intervals

    Returns:
        Dict with ``n``, ``T``, ``scale`` (a), ``shape`` (b), ``loglik``, ``info``
        (2x2, order (a, b)), ``cov``, ``se``, ``scaleCI`` and ``shapeCI``.
    """
    if not 0.0 < alpha < 1.0:
        raise ValueError('alpha must lie in (0,1).')
    if not (np.isscalar(T) and np.isfinite(T) and T > 0):
        raise ValueError('The horizon T must be a positive finite scalar.')
    t = np.asarray(times, dtype=float).ravel()
    n = t.size
    if n < 1:
        raise ValueError('At least one arrival is needed to fit the power law.')
    if np.any(t <= 0) or np.any(t > T):
        raise ValueError('The arrival times must lie in (0,T].')
    sum_log = float(np.sum(np.log(t)))
    denom = n * log(T) - sum_log
    if denom <= 0:
        raise ValueError('Every arrival is at T, so the power-law shape is unbounded.')
    b = n / denom
    a = n ** (1.0 / b) / T
    aT = a * T
    L = aT ** b
    ln_aT = log(aT)
    loglik = n * b * log(a) + n * log(b) + (b - 1.0) * sum_log - L
    # Negated second derivatives of ln L, Nelson and Leemis (2020) Section 3.2.
    i_aa = n * b / a ** 2 + b * (b - 1.0) * a ** (b - 2.0) * T ** b
    i_ab = -n / a + a ** (b - 1.0) * T ** b * (1.0 + b * ln_aT)
    i_bb = n / b ** 2 + L * ln_aT ** 2
    info = np.array([[i_aa, i_ab], [i_ab, i_bb]])
    cov = np.linalg.inv(info)
    se = np.sqrt(np.diag(cov))
    z = norminv(1.0 - alpha / 2.0)
    return {'n': int(n), 'T': float(T), 'scale': a, 'shape': b, 'loglik': loglik,
            'info': info, 'cov': cov, 'se': se,
            'scaleCI': np.array([a - z * se[0], a + z * se[0]]),
            'shapeCI': np.array([b - z * se[1], b + z * se[1]])}

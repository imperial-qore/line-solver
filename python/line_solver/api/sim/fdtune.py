"""
Optimally tuned central finite differences of a noisy evaluator.

Native Python twin of matlab/src/api/sim/sim_fd_emcfd.m, implementing the
Estimation-Minimization Central Finite-Difference (EM-CFD) scheme of
H. Li and H. Lam (2020), Optimally tuning finite-difference estimators,
Proceedings of the 2020 Winter Simulation Conference, 457-468.
"""

from math import floor, isfinite, sqrt
from typing import Any, Callable, Dict, Optional, Sequence

import numpy as np

from .dist import norminv


def sim_fd_emcfd_pilot_deltas(n1: int, pilot_scale: float,
                              max_step: float = float('inf')) -> np.ndarray:
    """
    The E-stage perturbation sizes of sim_fd_emcfd.

    Li and Lam draw the pilot perturbations i.i.d. as ``alpha_i n1^(-1/10)``
    with ``alpha_i`` normal. Only the even moments of that law enter the
    estimators, so the draw is replaced by the stratified half-normal quantiles
    ``pilot_scale n1^(-1/10) Phi^{-1}(1/2 + (i-1/2)/(2 n1))``: the same moments,
    no random-number stream to keep in step across the four codebases, and a
    bitwise reproducible estimate. Values above ``max_step`` are clipped to it.
    """
    i = np.arange(1, n1 + 1, dtype=float)
    q = np.array([norminv(0.5 + 0.5 * (k - 0.5) / n1) for k in i])
    d = pilot_scale * n1 ** (-0.1) * q
    return np.minimum(d, max_step)


def sim_fd_emcfd(fhat: Callable[[float, int], Any], x0: float, n: int,
                 lam: float = 0.2, pilot_scale: float = 0.1,
                 min_step: float = 0.0, max_step: float = float('inf'),
                 weights: Optional[Sequence[float]] = None) -> Dict[str, Any]:
    """
    Gradient of a noisy function by central differences with a tuned step.

    ``fhat(x, k)`` returns a noisy, unbiased estimate (scalar or vector of m
    components) of ``f(x)``; ``k`` in ``1..n`` is the replication index, which a
    simulation caller maps to a seed. Both evaluations of differencing pair k
    receive the same k, so a caller may pair them with common random numbers;
    distinct pairs must be independent.

    THE STEP IS NOT GUESSED, IT IS ESTIMATED. The MSE of the central difference
    with n2 pairs at step d is ``B^2 d^4 + sigma^2/(2 n2 d^2)`` with
    ``B = f'''(x0)/6`` and ``sigma^2 = Var fhat(x0)``, minimized at
    ``d* = (sigma^2/(4 n2 B^2))^(1/6)``. The E-stage spends
    ``n1 = max(3, floor(lam n))`` pairs at varied pilot steps (see
    sim_fd_emcfd_pilot_deltas) and regresses the differences on ``2d`` and
    ``2d^3`` (Li and Lam eq. (2)) to estimate B; sigma^2 is estimated from the
    regression residuals (eq. (3) takes the raw sample variance of the
    differences, which at a finite pilot step also counts the ``2 d f'`` signal
    spread; the residual form removes it and agrees asymptotically). The
    M-stage then runs the remaining ``n2 = n - n1`` pairs at ``d*`` and returns
    their average quotient. For a vector output one step serves all
    components: ``d*^6 = sum_j w_j sigma_j^2 / (4 n2 sum_j w_j B_j^2)``, the
    minimizer of the weighted MSE sum, with default weights ``1/fbar_j^2``
    (relative error; ``fbar_j`` the pilot mean of component j, zero weight
    where it vanishes).

    Args:
        fhat: noisy evaluator ``(x, k) -> scalar or array``
        x0: point at which the derivative is wanted
        n: total number of differencing pairs (2n evaluations), at least 4
        lam: E-stage allocation ratio in (0,1)
        pilot_scale: standard deviation of the pilot step law, in units of x
        min_step, max_step: bounds on every step used
        weights: optional per-component weights of the step criterion

    Returns:
        Dict with ``grad`` (m-vector), ``stderr`` (m-vector), ``delta`` (the
        M-stage step), ``B`` and ``sigma2`` (E-stage estimates), ``pilotGrad``
        (the E-stage regression slope), ``pilotDeltas``, ``weights``, ``n1``,
        ``n2``, ``nevals``.

    References:
        H. Li, H. Lam (2020). Optimally tuning finite-difference estimators.
        Proc. 2020 Winter Simulation Conference, 457-468.
    """
    n = int(n)
    if n < 4:
        raise ValueError('sim_fd_emcfd needs at least 4 differencing pairs, got %d.' % n)
    if not (0.0 < lam < 1.0):
        raise ValueError('The allocation ratio lam must lie in (0,1).')
    if not (pilot_scale > 0.0) or not isfinite(pilot_scale):
        raise ValueError('The pilot scale must be a positive finite number.')
    if not (min_step >= 0.0) or not (max_step > 0.0) or min_step > max_step:
        raise ValueError('The step bounds must satisfy 0 <= min_step <= max_step, max_step > 0.')
    n1 = max(3, int(floor(lam * n)))
    if n1 >= n:
        raise ValueError('The E-stage (%d pairs) leaves no pair for the M-stage; increase n.' % n1)
    n2 = n - n1

    def ev(x, k):
        return np.atleast_1d(np.asarray(fhat(float(x), int(k)), dtype=float)).ravel()

    # ---- E-stage ------------------------------------------------------
    d = sim_fd_emcfd_pilot_deltas(n1, pilot_scale, max_step)
    ys = []
    fsum = None
    for i in range(n1):
        fp = ev(x0 + d[i], i + 1)
        fm = ev(x0 - d[i], i + 1)
        ys.append(fp - fm)
        fsum = fp + fm if fsum is None else fsum + fp + fm
    Y = np.vstack(ys)                      # n1 x m
    m = Y.shape[1]
    fbar = fsum / (2.0 * n1)
    s2, s4, s6 = np.sum(d ** 2), np.sum(d ** 4), np.sum(d ** 6)
    s1y = d @ Y
    s3y = (d ** 3) @ Y
    det = s2 * s6 - s4 ** 2
    if det <= 0:
        raise ValueError('The pilot steps are degenerate; increase pilot_scale.')
    B = (s2 * s3y - s4 * s1y) / (2.0 * det)
    beta1 = (s6 * s1y - s4 * s3y) / (2.0 * det)
    resid = Y - np.outer(2.0 * d, beta1) - np.outer(2.0 * d ** 3, B)
    # Var(y) -> 2 sigma^2 as d -> 0 (independent evaluations), and the fit
    # spends two degrees of freedom.
    sigma2 = np.sum(resid ** 2, axis=0) / (n1 - 2) / 2.0

    if weights is None:
        w = np.zeros(m)
        nz = np.abs(fbar) > 0
        w[nz] = 1.0 / fbar[nz] ** 2
        if not np.any(nz):
            w[:] = 1.0
    else:
        w = np.asarray(weights, dtype=float).ravel()
        if w.size != m or np.any(w < 0) or not np.all(np.isfinite(w)):
            raise ValueError('The weights must be %d finite non-negative values.' % m)

    num = float(np.sum(w * sigma2))
    den = float(np.sum(w * B ** 2))
    if den > 0 and num > 0:
        delta = (num / (4.0 * n2 * den)) ** (1.0 / 6.0)
    elif den > 0:
        delta = min_step               # no noise: the bias alone sets the step
    else:
        delta = max_step if isfinite(max_step) else float(np.max(d))
    delta = min(max(delta, min_step), max_step)
    if not (delta > 0):
        delta = float(np.max(d))

    # ---- M-stage ------------------------------------------------------
    Q = np.empty((n2, m))
    for k in range(n2):
        idx = n1 + k + 1
        Q[k, :] = (ev(x0 + delta, idx) - ev(x0 - delta, idx)) / (2.0 * delta)
    grad = np.mean(Q, axis=0)
    stderr = (np.std(Q, axis=0, ddof=1) / sqrt(n2)) if n2 > 1 else np.full(m, np.nan)

    return {'grad': grad, 'stderr': stderr, 'delta': float(delta), 'B': B,
            'sigma2': sigma2, 'pilotGrad': beta1, 'pilotDeltas': d,
            'weights': w, 'n1': n1, 'n2': n2, 'nevals': 2 * n}

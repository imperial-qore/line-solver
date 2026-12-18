"""AMAP(2) fitting: acyclic MAPs of second order matching three moments and the
autocorrelation decay rate.

Port of m3a ``amap2_assemble.m``, ``amap2_fitall_gamma.m``,
``amap2_adjust_gamma.m`` and ``amap2_fit_gamma.m``. MAPs are represented as a
list ``[D0, D1]`` of numpy arrays, as elsewhere in the native Python m3a code.
"""
import math
from typing import List, Optional, Tuple

import numpy as np

DEGENTOL = 1e-8
R12TOL = 1e-6
TOL = 1e-2


def amap2_assemble(l1: float, l2: float, p1: float, p2: float, form: int) -> List[np.ndarray]:
    """AMAP(2) with the given phase means and branching probabilities."""
    if form == 1:
        D0 = np.array([[-1.0 / l1, p1 / l1], [0.0, -1.0 / l2]])
        D1 = np.array([[(1 - p1) / l1, 0.0], [(1 - p2) / l2, p2 / l2]])
    elif form == 2:
        D0 = np.array([[-1.0 / l1, p1 / l1], [0.0, -1.0 / l2]])
        D1 = np.array([[0.0, (1 - p1) / l1], [(1 - p2) / l2, p2 / l2]])
    else:
        raise ValueError('Invalid form: should be either 1 (gamma > 0) or 2 (gamma < 0)')
    return [D0, D1]


def _map_repair(D0: np.ndarray, D1: np.ndarray) -> List[np.ndarray]:
    """Generator repair of MATLAB map_normalize.m: drop imaginary parts, clamp
    negatives to zero and close each row of D0 + D1.

    NOTE: this is NOT what ``line_solver.api.mam.map_normalize`` does -- that
    one rescales a MAP to unit mean, which would destroy the fitted moments.
    """
    D0 = np.real(np.asarray(D0, dtype=complex)).astype(float).copy()
    D1 = np.real(np.asarray(D1, dtype=complex)).astype(float).copy()
    D0[D0 < 0] = 0.0
    D1[D1 < 0] = 0.0
    n = D0.shape[0]
    for i in range(n):
        D0[i, i] = 0.0
        D0[i, i] = -(D0[i, :].sum() + D1[i, :].sum())
    return [D0, D1]


def _feasible(r1: float, r2: float) -> bool:
    return (np.isreal(r1) and np.isreal(r2)
            and r1 >= -R12TOL and r1 <= 1 + R12TOL
            and r2 >= -R12TOL and r2 <= 1 + R12TOL)


def _fix(q: float) -> float:
    return max(min(q, 1.0), 0.0)


def amap2_fitall_gamma(M1: float, M2: float, M3: float, GAMMA: float) -> List[List[np.ndarray]]:
    """Every AMAP(2) matching (M1, M2, M3) and the decay rate GAMMA exactly."""
    SCV = (M2 - M1 ** 2) / M1 ** 2
    M3lb = 3 * M1 ** 3 * (3 * SCV - 1 + np.sqrt(2) * (1 - SCV) ** 1.5) if SCV <= 1 else np.nan

    if SCV <= 1 and abs(M3 - M3lb) < DEGENTOL:
        # at the lower bound of M3 the argument of the square root is zero
        tmp0 = 0.0
    else:
        tmp0 = (M3 ** 2 / 9 + ((8 * M1 ** 3) / 3 - 2 * M2 * M1) * M3
                - 3 * M1 ** 2 * M2 ** 2 + 2 * M2 ** 3)
        if tmp0 < 0:
            return []

    tmp1 = 3 * np.sqrt(tmp0)
    tmp2 = M3 - 3 * M1 * M2
    tmp3 = 6 * M2 - 12 * M1 ** 2

    if tmp0 == 0:
        n = 1
        h2v = [tmp2 / tmp3]
        h1v = [tmp2 / tmp3]
    else:
        n = 2
        h2v = [(tmp2 + tmp1) / tmp3, (tmp2 - tmp1) / tmp3]
        h1v = [h2v[1], h2v[0]]

    if min(h2v) <= 0:
        return []

    amaps: List[List[np.ndarray]] = []
    for j in range(n):
        h1 = h1v[j]
        h2 = h2v[j]
        if GAMMA >= 0:
            # first canonical form
            z = (M1 ** 2 * GAMMA ** 2
                 + (2 * M1 * h1 + 2 * M1 * h2 - 4 * h1 * h2 - 2 * M1 ** 2) * GAMMA
                 + M1 ** 2 - 2 * M1 * h1 - 2 * M1 * h2 + h1 ** 2 + 2 * h1 * h2 + h2 ** 2)
            if abs(z) < DEGENTOL:
                r2 = (h1 - M1 + h2 + GAMMA * M1) / (2 * h1)
                r1 = (M1 - h1 - M1 * r2 + h1 * r2) / (h2 - M1 * r2)
                if _feasible(r1, r2):
                    amaps.append(amap2_assemble(h1, h2, _fix(r1), _fix(r2), 1))
            elif z > 0:
                r2v = [(h1 - M1 + h2 - np.sqrt(z) + GAMMA * M1) / (2 * h1),
                       (h1 - M1 + h2 + np.sqrt(z) + GAMMA * M1) / (2 * h1)]
                for r2 in r2v:
                    r1 = (M1 - h1 - M1 * r2 + h1 * r2) / (h2 - M1 * r2)
                    if _feasible(r1, r2):
                        amaps.append(amap2_assemble(h1, h2, _fix(r1), _fix(r2), 1))
        else:
            # second canonical form
            r2 = (h1 - M1 + h2 + GAMMA * M1) / h1
            r1 = (r2 + (h1 + h2 - h1 * r2) / M1 - 2) / (r2 - 1)
            if _feasible(r1, r2):
                amaps.append(amap2_assemble(h1, h2, _fix(r1), _fix(r2), 2))
    return amaps


def _gamma_bounds(M1: float, M2a: float, M3a: float) -> Tuple[float, float]:
    """Feasible interval of the decay rate at the given normalized moments."""
    N2a = M2a / M1 ** 2
    N3a = M3a / (M2a * M1)
    if N2a < 2:
        lb = -(N2a * (N3a - 6) + 6) / (3 * N2a - 6)
        ub = -(2 * (0.5 * (N2a - 2) + 0.5 * np.sqrt(N2a ** 2 - 2 * N2a * N3a / 3)) ** 2) / (N2a - 2)
        ub = ub * (1 - TOL)
    elif N3a < 9 - 12 / N2a:
        lb = -(N2a * (N3a - 6) + 6) / (3 * N2a - 6)
        ub = 1 - TOL
    else:
        x1 = np.sqrt(N2a * (N2a * (18 * N2a + N3a * (N3a - 18) - 27) + 24 * N3a))
        x2 = N2a * (N3a - 9)
        lb = (x2 - x1 + 12) / (x2 + x1 + 12)
        ub = 1 - TOL
    return float(lb), float(ub)


_ADJUST_TOL = 1e-2


def _nonlcon_theoretical(M1, xM2, xM3, xGAMMA):
    """The five feasibility residuals c(x) <= 0 of amap2_adjust_gamma.m."""
    n2 = xM2 / M1 ** 2
    n3 = xM3 / (M1 * xM2)

    # The moment-bound formulas are only defined on 3/2 <= n2 < 2, so they are
    # evaluated at a CLAMPED n2: an iterate below 3/2 (which constraint 1 pushes
    # back) or at exactly 2 would leave the third-moment rows at zero and M3
    # unconstrained while constraint 1 is satisfied to solver tolerance.
    n2b = min(max(n2, 1.5), 2 - 1e-12)
    p2 = 3 * (n2b - 2) / (3 * n2b) * (-2 * np.sqrt(3) / np.sqrt(12 - 6 * n2b) - 1)
    a2 = (n2b - 2) / (p2 * (1 - n2b) + np.sqrt(p2 ** 2 + (2 * p2 * (n2b - 2))))
    l2 = 3 * (a2 + 1) / (a2 * p2 + 1) - (6 * a2) / (2 + a2 * p2 * (2 * a2 + 2))
    u2 = 6 * (n2b - 1) / n2b

    eps = 1e-8
    c = np.zeros(5)
    c[0] = 1.5 - n2                       # CONSTRAINT 1: 3/2 <= n2
    if n2 <= 2:
        c[1] = l2 - n3                    # CONSTRAINT 2: l2 <= n3
        c[2] = n3 - u2                    # CONSTRAINT 3: n3 <= u2
    else:
        c[1] = 1.5 * n2 - n3 + eps        # CONSTRAINT 2: 3/2 n2 < n3
        c[2] = 0.0                        # CONSTRAINT 3: disabled

    with np.errstate(invalid='ignore', divide='ignore'):
        lb1 = -(n2 * (n3 - 6) + 6) / (3 * n2 - 6)
        ub1 = -(2 * (0.5 * (n2 - 2) + 0.5 * np.sqrt(n2 ** 2 - (2 * n2 * n3) / 3)) ** 2) \
            / (n2 - 2)
        tmp1 = n2 * (n3 - 9)
        tmp2 = np.sqrt(n2 * (n2 * (18 * n2 + n3 * (n3 - 18) - 27) + 24 * n3))
        lb2 = (tmp1 - tmp2 + 12) / (tmp1 + tmp2 + 12)
    if n2 < 2:
        c[3] = lb1 - xGAMMA
        c[4] = xGAMMA - ub1
    elif n2 > 2 and n3 < 9 - 12 / n2:
        c[3] = lb1 - xGAMMA
        c[4] = xGAMMA - 1
    elif n2 > 2:
        c[3] = lb2 - xGAMMA
        c[4] = xGAMMA - 1
    return np.nan_to_num(c, nan=1.0, posinf=1.0, neginf=-1.0)


# Shared deterministic search of amap2_adjust_gamma (methods 1, 2 and 4). The
# constants, the evaluation order of every expression and the tie rules are the
# same in the MATLAB, JAR, Python and C++ codebases, so all four return the same
# answer up to floating-point rounding. Plain floats and math.sqrt are used on
# purpose: numpy scalars would route some operations through different code.
_AMAP2_GRID = 100
_AMAP2_GOLDEN = 60
_INF = math.inf


def _amap2_gridpt(a, b, k):
    if k == _AMAP2_GRID:
        return b
    return a + ((b - a) * k) / _AMAP2_GRID


def _amap2_golden1d(h, a, b):
    """Grid scan then golden section around the best grid point.

    Returns (xbest, fbest); ties keep the earlier point.
    """
    fa = h(a)
    if not (b > a):
        return a, fa
    kbest = 0
    fgrid = fa
    for k in range(1, _AMAP2_GRID + 1):
        fk = h(_amap2_gridpt(a, b, k))
        if fk < fgrid:
            fgrid = fk
            kbest = k
    xgrid = _amap2_gridpt(a, b, kbest)
    if fgrid == _INF:
        return xgrid, fgrid
    lo = _amap2_gridpt(a, b, max(kbest - 1, 0))
    hi = _amap2_gridpt(a, b, min(kbest + 1, _AMAP2_GRID))
    r = (3 - math.sqrt(5)) / 2
    c = lo + r * (hi - lo)
    d = hi - r * (hi - lo)
    fc = h(c)
    fd = h(d)
    for _ in range(_AMAP2_GOLDEN):
        if fc <= fd:
            hi = d
            d = c
            fd = fc
            c = lo + r * (hi - lo)
            fc = h(c)
        else:
            lo = c
            c = d
            fc = fd
            d = hi - r * (hi - lo)
            fd = h(d)
    if fc <= fd:
        xg, fg = c, fc
    else:
        xg, fg = d, fd
    if fg < fgrid:
        return xg, fg
    return xgrid, fgrid


def _amap2_trim(lo, hi, target, F, c):
    """Cut [lo, hi] to the points whose own term c*(x/target-1)^2 does not
    exceed the incumbent objective F (1% margin); without a finite incumbent an
    unbounded interval is cut at ten times its scale."""
    if F < _INF:
        s = 1.01 * math.sqrt(F / c)
        lo = max(lo, target * (1 - s))
        hi = min(hi, target * (1 + s))
    elif hi == _INF:
        hi = 10 * max(lo, target)
    return lo, hi


def _amap2_m3_bounds(n2):
    """Normalized third-moment interval of an AMAP(2), 3/2 <= n2 < 2."""
    p2 = 3 * (n2 - 2) / (3 * n2) * (-2 * math.sqrt(3) / math.sqrt(12 - 6 * n2) - 1)
    a2 = (n2 - 2) / (p2 * (1 - n2) + math.sqrt(p2 * p2 + (2 * p2 * (n2 - 2))))
    l2 = 3 * (a2 + 1) / (a2 * p2 + 1) - (6 * a2) / (2 + a2 * p2 * (2 * a2 + 2))
    u2 = 6 * (n2 - 1) / n2
    return l2, u2


def _amap2_gamma_interval(n2, n3, tol):
    """Theoretical GAMMA interval intersected with [-1, 1-tol]: (ok, lo, hi)."""
    if n2 < 2:
        lb = -(n2 * (n3 - 6) + 6) / (3 * n2 - 6)
        disc = n2 * n2 - ((2 * n2) * n3) / 3
        if disc < 0:
            return False, 0.0, 0.0
        t = 0.5 * (n2 - 2) + 0.5 * math.sqrt(disc)
        ub = -(2 * t * t) / (n2 - 2)
    elif n2 > 2:
        if n3 < 9 - 12 / n2:
            lb = -(n2 * (n3 - 6) + 6) / (3 * n2 - 6)
        else:
            arg = n2 * (n2 * (18 * n2 + n3 * (n3 - 18) - 27) + 24 * n3)
            if arg < 0:
                return False, 0.0, 0.0
            x1 = math.sqrt(arg)
            x2 = n2 * (n3 - 9)
            lb = (x2 - x1 + 12) / (x2 + x1 + 12)
        ub = 1.0
    else:
        lb = -1.0
        ub = 1.0
    lo = max(lb, -1.0)
    hi = min(ub, 1 - tol)
    return lo <= hi, lo, hi


def _amap2_clamp(x, lo, hi):
    if x < lo:
        return lo
    if x > hi:
        return hi
    return x


def _amap2_gamma_bounds_checked(M1, M2a, M3a, tol):
    """GAMMA interval of methods 3 and 4 (upper end shrunk by tol):
    (ok, lb, ub), ok False when a square-root argument is negative."""
    N2a = M2a / (M1 * M1)
    N3a = M3a / (M2a * M1)
    if N2a < 2:
        lb = -(N2a * (N3a - 6) + 6) / (3 * N2a - 6)
        disc = N2a * N2a - ((2 * N2a) * N3a) / 3
        if disc < 0:
            return False, 0.0, 0.0
        t = 0.5 * (N2a - 2) + 0.5 * math.sqrt(disc)
        ub = -(2 * t * t) / (N2a - 2)
        ub = ub * (1 - tol)
    elif N3a < 9 - 12 / N2a:
        lb = -(N2a * (N3a - 6) + 6) / (3 * N2a - 6)
        ub = 1 - tol
    else:
        arg = N2a * (N2a * (18 * N2a + N3a * (N3a - 18) - 27) + 24 * N3a)
        if arg < 0:
            return False, 0.0, 0.0
        x1 = math.sqrt(arg)
        x2 = N2a * (N3a - 9)
        lb = (x2 - x1 + 12) / (x2 + x1 + 12)
        ub = 1 - tol
    return True, lb, ub


def amap2_adjust_gamma(M1: float, M2: float, M3: float, GAMMA: float,
                       weights: Optional[np.ndarray] = None, method: int = 3,
                       constraints: int = 2) -> Tuple[float, float, float]:
    """Nearest feasible (M2, M3, GAMMA) for an AMAP(2).

    Args:
        M1, M2, M3: moments of the marginal distribution
        GAMMA: autocorrelation decay rate
        weights: three-element vector weighting M2, M3, GAMMA; default
            [10, 1, 10]. Ignored by method 3; the M2 entry is ignored by
            methods 2 and 4.
        method: 1) search on (M2, M3, GAMMA) minimizing the weighted relative
               distance;
            2) fit M2 as closely as possible, then search on (M3, GAMMA);
            3) (default) prioritize M2, then M3, then GAMMA;
            4) prioritize M2, then GAMMA, then M3, by a bounded 1-D search on
               M3 minimizing w2*(M3a/M3-1)^2 + w3*(GAMMAa/GAMMA-1)^2.
        constraints: methods 1 and 2 only. 2 (default) uses the theoretical
            AMAP(2) region; 1 additionally requires amap2_fitall_gamma to
            return at least one AMAP(2) at the point.

    Returns:
        (M2a, M3a, GAMMAa), a feasible triple; M1 is always feasible.

    Note:
        Methods 1, 2 and 4 run the deterministic search shared with the
        MATLAB, JAR and C++ codebases (see amap2_adjust_gamma.m): GAMMA is
        eliminated exactly by clamping, then each 1-D search is a 101-point
        grid followed by 60 golden-section steps. All four agree up to
        floating-point rounding.
    """
    from line_solver.api.mam.aph2_fitting import aph2_adjust

    if weights is None:
        weights = [10.0, 1.0, 10.0]
    w = [float(v) for v in np.asarray(weights, dtype=float).ravel()]
    M1 = float(M1)
    M2 = float(M2)
    M3 = float(M3)
    GAMMA = float(GAMMA)
    tol = _ADJUST_TOL
    if constraints not in (1, 2):
        raise ValueError('amap2_adjust_gamma: invalid constraints option %r'
                         % (constraints,))
    if method not in (1, 2, 3, 4):
        raise ValueError('amap2_adjust_gamma: invalid method %r for adjusting '
                         'AMAP(2) characteristics' % (method,))
    if method != 3 and (M2 == 0 or M3 == 0 or GAMMA == 0):
        raise ValueError('amap2_adjust_gamma: methods 1, 2 and 4 minimize a '
                         'relative deviation, which is undefined when a target '
                         'is zero; use method 3')

    if method == 3:
        # priorities are M2 > M3 > GAMMA
        M2a, M3a = aph2_adjust(M1, M2, M3)
        lb, ub = _gamma_bounds(M1, M2a, M3a)
        GAMMAa = max(lb, min(GAMMA, ub))
        return float(M2a), float(M3a), float(GAMMAa)

    def gamma12(M2x, M3x):
        _, lo, hi = _amap2_gamma_interval(M2x / (M1 * M1), M3x / (M1 * M2x), tol)
        return _amap2_clamp(GAMMA, lo, hi)

    def eval12(M2x, M3x, withM2):
        ok, lo, hi = _amap2_gamma_interval(M2x / (M1 * M1), M3x / (M1 * M2x), tol)
        if not ok:
            return _INF
        G = _amap2_clamp(GAMMA, lo, hi)
        if constraints == 1 and not amap2_fitall_gamma(M1, M2x, M3x, G):
            return _INF
        d3 = (M3x - M3) / M3 * w[1]
        dg = (G - GAMMA) / GAMMA * w[2]
        if withM2:
            d2 = (M2x - M2) / M2 * w[0]
            return (d2 * d2 + d3 * d3) + dg * dg
        return d3 * d3 + dg * dg

    if method == 1:
        if w[0] <= 0 or w[1] <= 0:
            raise ValueError('amap2_adjust_gamma: method 1 requires positive '
                             'weights on M2 and M3')
        # incumbent: the closed-form method 3 point
        M2i, M3i = aph2_adjust(M1, M2, M3)
        F = eval12(float(M2i), float(M3i), True)
        c2 = w[1] * w[1]

        def inner1(M2x):
            n2 = M2x / (M1 * M1)
            if n2 < 1.5:
                return _INF, M2x
            if n2 <= 2:
                l2, u2 = _amap2_m3_bounds(min(n2, 2 - 1e-12))
                lo = l2 * M1 * M2x
                hi = u2 * M1 * M2x
            else:
                lo = (1.5 * n2 + 1e-8) * M1 * M2x
                hi = _INF
            lo, hi = _amap2_trim(lo, hi, M3, F, c2)
            if hi < lo:
                return _INF, lo
            x, f = _amap2_golden1d(lambda y: eval12(M2x, y, True), lo, hi)
            return f, x

        M2lo, M2hi = _amap2_trim(1.5 * (M1 * M1), _INF, M2, F, w[0] * w[0])
        M2a, f = _amap2_golden1d(lambda x: inner1(x)[0], M2lo, M2hi)
        if f == _INF:
            raise ValueError('amap2_adjust_gamma: no feasible point found')
        _, M3a = inner1(M2a)
        return float(M2a), float(M3a), float(gamma12(M2a, M3a))

    if method == 2:
        if w[1] <= 0:
            raise ValueError('amap2_adjust_gamma: method 2 requires a positive '
                             'weight on M3')
        # force feasibility of the second moment
        M2a = max(1.5 * (M1 * M1), M2)
        # the M3 interval comes from the ADJUSTED second moment
        n2 = M2a / (M1 * M1)
        if 1.5 <= n2 < 2:
            l2, u2 = _amap2_m3_bounds(n2)
            fm3 = (l2 + (u2 - l2) / 2) * M1 * M2a
            m3_lb = l2 * M1 * M2a
            m3_ub = u2 * M1 * M2a
        else:
            fm3 = 1.5 * M2a * M2a / M1 + tol
            m3_lb = fm3
            m3_ub = _INF
        F = eval12(M2a, fm3, False)
        lo, hi = _amap2_trim(m3_lb, m3_ub, M3, F, w[1] * w[1])
        M3a, f = _amap2_golden1d(lambda x: eval12(M2a, x, False), lo, hi)
        if f == _INF:
            raise ValueError('amap2_adjust_gamma: no feasible point found')
        return float(M2a), float(M3a), float(gamma12(M2a, M3a))

    # method 4: priorities are M2 > GAMMA > M3
    M1sq = M1 * M1
    scv = ((M2 - M1sq) / M1sq)
    if scv < 0.5:
        M2a = 1.5 * M1sq
        scva = ((M2a - M1sq) / M1sq)
    else:
        M2a = M2
        scva = scv
    M1cu = M1 * M1 * M1
    if scva <= 1:
        d = 1 - scva
        m3_lb = 3 * M1cu * (3 * scva - 1 + math.sqrt(2) * d * math.sqrt(d))
        m3_ub = 6 * M1cu * scva
    else:
        m3_lb = 1.5 * M1cu * (1 + scva) * (1 + scva)
        m3_ub = _INF
    if abs(m3_lb - m3_ub) < tol:
        # exponential
        return float(M2a), float((m3_lb + m3_ub) / 2), 0.0

    def eval4(M3x):
        ok, lb, ub = _amap2_gamma_bounds_checked(M1, M2a, M3x, tol)
        if not ok:
            return _INF
        G = max(lb, min(GAMMA, ub))
        dd = M3x / M3 - 1
        e = G / GAMMA - 1
        return w[1] * (dd * dd) + w[2] * (e * e)

    lo = m3_lb + tol
    F = eval4(lo)
    lo, hi = _amap2_trim(lo, m3_ub, M3, F, w[1])
    M3a, f = _amap2_golden1d(eval4, lo, hi)
    if f == _INF:
        raise ValueError('amap2_adjust_gamma: no feasible point found')
    _, lb, ub = _amap2_gamma_bounds_checked(M1, M2a, M3a, tol)
    GAMMAa = max(lb, min(GAMMA, ub))
    return float(M2a), float(M3a), float(GAMMAa)


def amap2_fit_gamma(M1: float, M2: float, M3: float, GAMMA: float
                    ) -> Tuple[List[np.ndarray], List[List[np.ndarray]]]:
    """AMAP(2) fitting the given moments and decay rate.

    Returns (AMAP, AMAPS): the preferred fit and every candidate form. Falls
    back to the nearest feasible characteristics, and finally to a Poisson
    process, exactly as ``amap2_fit_gamma.m`` does.
    """
    if abs(M2 - 2 * M1 ** 2) < 1e-6:
        # coefficient of variation one: marked Poisson process
        amap = [np.array([[-1.0 / M1]]), np.array([[1.0 / M1]])]
        return amap, [amap]

    amaps = amap2_fitall_gamma(M1, M2, M3, GAMMA)
    amaps = [_map_repair(m[0], m[1]) for m in amaps]

    if not amaps:
        M2a, M3a, GAMMAa = amap2_adjust_gamma(M1, M2, M3, GAMMA)
        amaps = amap2_fitall_gamma(M1, M2a, M3a, GAMMAa)

    if not amaps:
        amap = [np.array([[-1.0 / M1]]), np.array([[1.0 / M1]])]
        return amap, [amap]

    return amaps[0], amaps


def amap2_fit_gamma_map(MAP) -> Tuple[List[np.ndarray], List[List[np.ndarray]]]:
    """AMAP(2) fitting the characteristics of another MAP."""
    from line_solver.api.mam.map_analysis import map_gamma, map_moment
    D0, D1 = (np.asarray(MAP[0], float), np.asarray(MAP[1], float))
    return amap2_fit_gamma(map_moment(D0, D1, 1), map_moment(D0, D1, 2),
                           map_moment(D0, D1, 3), map_gamma(D0, D1))


def amap2_fit_gamma_trace(T) -> Tuple[List[np.ndarray], List[List[np.ndarray]]]:
    """AMAP(2) fitting the characteristics of a trace of inter-arrival times."""
    T = np.asarray(T, dtype=float).ravel()
    M1 = float(np.mean(T))
    M2 = float(np.mean(T ** 2))
    M3 = float(np.mean(T ** 3))
    # amap2_fit_gamma_trace.m reads the decay rate off trace_gamma, the robust
    # geometric fit of the whole ACF, not off a lag-2 / lag-1 ratio.
    from line_solver.api.trace.trace_analysis import trace_gamma
    GAMMA = float(np.asarray(trace_gamma(T), dtype=float).ravel()[0])
    return amap2_fit_gamma(M1, M2, M3, GAMMA)

"""MAMAP(2,2) fitting on a moment plus the class TRANSITION probabilities.

Port of the m3a ``mamap22`` family: ``mamap2m_can1_coefficients.m`` and
``mamap2m_can2_coefficients.m``, ``mamap22_fit_fs_multiclass.m`` and
``mamap22_fit_bs_multiclass.m``, and the six drivers
``mamap22_fit_gamma_{fs,bs}{,_mmap,_trace}.m``. Cross-checked against
``cpp/include/line/api/mam/mamap22_fit_{fs,bs}.h`` and
``jline/api/mam/Mamap2m_coefficients.java``. An MMAP is a list
``[D0, D1, D11, ..., D1m]``.

TWO CLASSES ONLY, by construction: sigma is a class-to-class transition
probability and the closed forms below invert its (1,1) entry alone. The
reference refuses otherwise and so does this.

Unlike the F+B fitter of :mod:`mamap2m`, which is affine in the marking and
therefore a quadratic program, the moment-plus-sigma relation is a RATIO: one of
the three marking probabilities is a quadratic in the moment over a linear
denominator, and the other two follow linearly from it. That inverse is closed
form and EXACT whenever its answer lands in the unit box.

THE REPAIR. When the closed form lands outside the box and the caller asked for
``adjust``, the moment and sigma are moved to the nearest (weighted) pair the
form can reach, on each side of the mean, and the better of the two sides and
the trivial marking is kept. The program is NONCONVEX -- the marking equality is
bilinear -- and the m3a original hands it to YALMIP's ``bmibnb``. It is solved
here EXACTLY instead (:func:`_bilinear_repair`): for a fixed moment the problem
is a one-dimensional convex quadratic whose minimizer is a clamp, so the global
optimum lies among finitely many breakpoints and stationary points, all
enumerated in closed form. The same algorithm is used in all four codebases, so
none of them depends on YALMIP.
"""
import warnings
from typing import List, Optional, Sequence, Tuple

import numpy as np

from .amap2 import amap2_fit_gamma, amap2_fitall_gamma, _map_repair
from .maph2m import maph2m_fit_multiclass

DEGENTOL = 1e-6
DENUMTOL = 1e-12


class Mamap22Unsupported(NotImplementedError):
    """Kept for API compatibility; the nonconvex repair is now solved exactly and never raises it."""


# ---------------------------------------------------------------------------
# coefficient tables
# ---------------------------------------------------------------------------

def mamap2m_can1_coefficients(h1: float, h2: float, r1: float, r2: float
                              ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Marking coefficients of the FIRST canonical AMAP(2) form (gamma > 0).

    G holds the per-flow contributions to the class probability, the sigma and
    the moments; U the quadratic terms; Y three determinants of G that decide
    whether the system is solvable. Indices here are 0-based, so ``G[0]`` is the
    reference's ``G(1)``.

    REFERENCE TYPO, corrected here as in the JAR and in C++.
    ``mamap2m_can1_coefficients.m`` assigns ``G(10)`` twice in consecutive
    lines, so ``(r1*r2^2)/(r1*r2-r2+1)`` is discarded and ``G(9)`` is left at
    zero. It belongs at ``G(9)``, which is the only reading under which the
    table has no hole. Y does not read it, so the three determinants are
    unaffected.
    """
    A = r2 * (r1 - 1.0) + 1.0
    B = r1 * r2 - r2 + 1.0
    if A == 0.0 or B == 0.0:
        raise ValueError('mamap2m_can1_coefficients: the canonical denominators vanish at '
                         'this (r1, r2); the marking coefficients are undefined there')

    G = np.zeros(15)
    U = np.zeros(12)
    Y = np.zeros(3)

    G[0] = 1.0 - r1 / A
    G[1] = -(r1 * (r2 - 1.0)) / B
    G[2] = (r1 * r2) / B
    G[3] = (r1 * (r1 - 1.0)) / A - r1 + 1.0
    G[4] = -(r1 * (r1 - 1.0) * (r2 - 1.0) * (r2 - 2.0)) / B
    G[5] = (r1 * r2 * (r1 - 1.0) * (r2 - 1.0)) / B
    G[6] = (r1 ** 2 * (r2 - 1.0) ** 2) / A
    G[7] = -(r1 * r2 * (r1 + 1.0) * (r2 - 1.0)) / B
    G[8] = (r1 * r2 ** 2) / B                       # the reference's discarded G(10)
    G[9] = h1 - (h1 * r1) / A
    G[10] = -(r1 * (r2 - 1.0) * (h1 + h2 - h1 * r2)) / B
    G[11] = (r1 * r2 * (h1 + h2 - h1 * r2)) / B
    G[12] = ((h1 + h2 * r1) * (r1 - 1.0) * (r2 - 1.0)) / B
    G[13] = -(r1 * (h1 + h2 * r1) * (r2 - 1.0)) / B
    G[14] = (h2 * r1 * r2) / B

    t1 = h1 - h2 + h2 * r1
    U[0] = B ** 2
    U[1] = -B * (2.0 * h1 - h1 * r1 - 2.0 * h1 * r2 + 3.0 * h2 * r1 - h2 * r1 ** 2
                 + h2 * r1 ** 2 * r2 + h1 * r1 * r2 - h2 * r1 * r2)
    U[2] = r1 * (r2 - 1.0) * t1 ** 2
    U[3] = B * (h2 ** 2 * r1 - h1 ** 2 * r2 + h1 ** 2 + h1 * h2 * r1 - h1 * h2 * r1 * r2)
    U[4] = -r1 * (r2 - 1.0) * B * t1
    U[5] = r1 * (r2 - 1.0) * (h1 - h1 * r2 + h2 * r1) * t1
    t2 = h2 - h1 * r2
    U[6] = B ** 2
    U[7] = -B * (2.0 * h1 - 2.0 * h1 * r2 + h2 * r1 - h1 * r1 * r2 ** 2
                 + h1 * r1 * r2 + h2 * r1 * r2)
    U[8] = r1 * t2 ** 2 * (r2 - 1.0)
    U[9] = B * (h2 ** 2 * r1 - h1 ** 2 * r2 + h1 ** 2 + h1 * h2 * r1 - h1 * h2 * r1 * r2)
    U[10] = -r1 * t2 * (r2 - 1.0) * B
    U[11] = r1 * t2 * (r2 - 1.0) * (h1 - h1 * r2 + h2 * r1)

    Y[0] = (G[0] * G[10] * G[14] - G[0] * G[11] * G[13] - G[1] * G[9] * G[14]
            + G[1] * G[11] * G[12] + G[2] * G[9] * G[13] - G[2] * G[10] * G[12])
    Y[1] = G[2] * G[12] - G[0] * G[14]
    Y[2] = G[9] * G[2] - G[11] * G[0]
    return G, U, Y


def mamap2m_can2_coefficients(h1: float, h2: float, r1: float, r2: float
                              ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Marking coefficients of the SECOND canonical AMAP(2) form (gamma < 0).

    The reference names the three tables E, V and Z; the roles are those of G, U
    and Y in :func:`mamap2m_can1_coefficients`.
    """
    A = r2 * (r1 - 1.0) - r1 + 2.0
    B = r1 * (r2 - 1.0) - r2 + 2.0
    C = r1 + r2 - r1 * r2 - 2.0
    if A == 0.0 or B == 0.0 or C == 0.0:
        raise ValueError('mamap2m_can2_coefficients: the canonical denominators vanish at '
                         'this (r1, r2); the marking coefficients are undefined there')

    E = np.zeros(14)
    V = np.zeros(12)
    Z = np.zeros(3)

    E[0] = 1.0 - 1.0 / A
    E[1] = -(r2 - 1.0) / B
    E[2] = r2 / B
    E[3] = (r2 - 2.0) / B - r2 + 2.0
    E[4] = r2 - r2 / B
    E[5] = -(r1 * (r2 - 1.0) ** 2) / C
    E[6] = -r2 - (r2 * (2.0 * r2 - 3.0)) / B
    E[7] = r2 ** 2 / A
    E[8] = h1 - h1 / A
    E[9] = h1 * (r2 - 1.0) - ((r2 - 1.0) * (2.0 * h1 + h2 - h1 * r2)) / B
    E[10] = (r2 * (2.0 * h1 + h2 - h1 * r2)) / B - h1 * r2
    E[11] = h2 - h2 / A
    E[12] = ((h1 + h2 * r1) * (r2 - 1.0)) / C
    E[13] = (h2 * r2) / B

    t1 = h1 - h2 + h2 * r1
    t2 = h1 - h2 - h1 * r1 + h1 * r1 * r2
    V[0] = -C ** 2
    V[1] = -C * (2.0 * h1 + 2.0 * h2 - h1 * r2 - h2 * r2 + h2 * r1 * r2)
    V[2] = h2 * (2.0 * h1 - h1 * r2 + h2 * r1) * C
    V[3] = (r2 - 1.0) * t1 ** 2
    V[4] = t1 * (2.0 * r2 - r1 * r2 + r1 * r2 ** 2 - r2 ** 2)
    V[5] = -(h1 * r2 + h2 * r2 - h1 * r2 ** 2) * t1
    V[6] = -C ** 2
    V[7] = -C * (2.0 * h1 + 2.0 * h2 - h1 * r2 - h2 * r2 + h1 * r1 * r2 ** 2 - h1 * r1 * r2)
    V[8] = h1 * C * (2.0 * h2 + h1 * r1 - h2 * r2 + h1 * r1 * r2 ** 2 - 2.0 * h1 * r1 * r2)
    V[9] = (r2 - 1.0) * t2 ** 2
    V[10] = -r2 * t2 * C
    V[11] = -r2 * (h1 + h2 - h1 * r2) * t2

    Z[0] = (E[9] * E[11] * E[2] - E[9] * E[13] * E[0] - E[10] * E[11] * E[1]
            + E[10] * E[12] * E[0] - E[12] * E[2] * E[8] + E[13] * E[1] * E[8])
    Z[1] = E[11] * E[1] - E[12] * E[0]
    Z[2] = E[9] * E[0] - E[1] * E[8]
    return E, V, Z


# ---------------------------------------------------------------------------
# shared helpers
# ---------------------------------------------------------------------------

def _canonical_form(D0: np.ndarray, D1: np.ndarray, who: str) -> int:
    """Which of the two canonical acyclic forms this AMAP(2) is in."""
    if D0.shape[0] != 2:
        raise ValueError('%s: Underlying MAP must be of second-order.' % who)
    if D0[1, 0] != 0:
        raise ValueError('%s: Underlying MAP must be acyclic' % who)
    if D1[0, 1] == 0:
        return 1
    if D1[0, 0] == 0:
        return 2
    raise ValueError('%s: Underlying MAP must be in canonical acyclic form' % who)


def _rebuild(h1: float, h2: float, r1: float, r2: float, form: int) -> List[np.ndarray]:
    """The AMAP(2) of the perturbed (h1, h2, r1, r2), in the given form."""
    from line_solver.api.mam.map_analysis import map_normalize
    D0 = np.array([[-1.0 / h1, r1 / h1], [0.0, -1.0 / h2]])
    if form == 1:
        D1 = np.array([[(1.0 - r1) / h1, 0.0], [r2 / h2, (1.0 - r2) / h2]])
    else:
        D1 = np.array([[0.0, (1.0 - r1) / h1], [r2 / h2, (1.0 - r2) / h2]])
    return list(map_normalize(D0, D1))


def _mark(D1: np.ndarray, form: int, q1: float, q2: float, q3: float) -> List[np.ndarray]:
    """The two marked matrices D11, D12 of a marking (q1, q2, q3).

    The marking is clamped into [0, 1] first, as the reference's `fix` does: it
    is admitted within `feastol` of the box and must be a probability here.
    """
    q1 = min(max(q1, 0.0), 1.0)
    q2 = min(max(q2, 0.0), 1.0)
    q3 = min(max(q3, 0.0), 1.0)
    if form == 1:
        m1 = np.array([[q1, 0.0], [q2, q3]])
        m2 = np.array([[1.0 - q1, 0.0], [1.0 - q2, 1.0 - q3]])
    else:
        m1 = np.array([[0.0, q1], [q2, q3]])
        m2 = np.array([[0.0, 1.0 - q1], [1.0 - q2, 1.0 - q3]])
    return [D1 * m1, D1 * m2]


def _project_interval(coefs: Sequence[float], offs: Sequence[float], target: float,
                      who: str) -> float:
    """Minimize (x/target - 1)^2 over {x in [1e-6, 1e6]: 0 <= c_i x + o_i <= 1}.

    The reference solves this with an interior-point QP over one variable, whose
    objective ``0.5 x' H x + h' x`` with ``H = 2/target^2`` and ``h = -2/target``
    is ``(x/target - 1)^2 - 1``. On an interval the minimizer is the projection
    of ``target``, so this is the same optimum, not a substitute for it.
    """
    lo, hi = 1e-6, 1e6
    for c, o in zip(coefs, offs):
        if abs(c) < DENUMTOL:
            continue
        a, b = -o / c, (1.0 - o) / c
        lo = max(lo, min(a, b))
        hi = min(hi, max(a, b))
    if not lo <= hi:
        raise ValueError('%s: the one-variable repair has an empty feasible interval '
                         'for these targets' % who)
    return min(max(float(target), lo), hi)


def _real_roots(c: Sequence[float]) -> List[float]:
    """Real roots of the polynomial ``c[0] + c[1] x + ... + c[3] x^3`` (degree <= 3).

    Leading coefficients that are negligible against the largest one are
    dropped, so a cubic that is numerically a quadratic is solved as one. The
    cubic is solved by Cardano/Viete and every root is then polished by two
    Newton steps. Returns [] for the zero polynomial.
    """
    c = [float(v) for v in c] + [0.0] * (4 - len(c))
    scale = max(abs(v) for v in c)
    if scale == 0.0:
        return []
    d = 3
    while d > 0 and abs(c[d]) <= 1e-14 * scale:
        d -= 1
    if d == 0:
        return []
    if d == 1:
        roots = [-c[0] / c[1]]
    elif d == 2:
        a, b, k = c[2], c[1], c[0]
        disc = b * b - 4.0 * a * k
        if disc < 0.0:
            if disc < -1e-12 * b * b:
                return []
            disc = 0.0
        sq = np.sqrt(disc)
        qq = -0.5 * (b + (sq if b >= 0.0 else -sq))
        roots = [qq / a] if qq == 0.0 else [qq / a, k / qq]
    else:
        a, b, k = c[2] / c[3], c[1] / c[3], c[0] / c[3]
        # depressed cubic t^3 + P t + Q with x = t - a/3
        P = b - a * a / 3.0
        Q = 2.0 * a ** 3 / 27.0 - a * b / 3.0 + k
        disc = (Q / 2.0) ** 2 + (P / 3.0) ** 3
        if disc > 0.0:
            sq = np.sqrt(disc)
            roots = [float(np.cbrt(-Q / 2.0 + sq) + np.cbrt(-Q / 2.0 - sq)) - a / 3.0]
        elif P == 0.0:
            roots = [-a / 3.0]
        else:
            m = 2.0 * np.sqrt(-P / 3.0)
            arg = 3.0 * Q / (P * m)
            th = np.arccos(min(1.0, max(-1.0, arg))) / 3.0
            roots = [m * np.cos(th - 2.0 * np.pi * j / 3.0) - a / 3.0 for j in range(3)]
    out = []
    for x in roots:
        for _ in range(2):
            f = c[0] + x * (c[1] + x * (c[2] + x * c[3]))
            df = c[1] + x * (2.0 * c[2] + x * 3.0 * c[3])
            if df == 0.0:
                break
            x -= f / df
        out.append(float(x))
    return out


def _polymul(a: Sequence[float], b: Sequence[float]) -> List[float]:
    out = [0.0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i + j] += u * v
    return out


def _polysub(a: Sequence[float], b: Sequence[float]) -> List[float]:
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0.0) - (b[i] if i < len(b) else 0.0) for i in range(n)]


def _bilinear_repair(alpha: Sequence[float], beta: Sequence[float], gamma: Sequence[float],
                     d0: float, d1: float, n0: float, n1: float, n2: float, c: float,
                     X: float, St: float, wx: float, ws: float, xlo: float, xhi: float
                     ) -> Tuple[bool, float, float, float]:
    """Global optimum of the hybrid-space repair of the MAMAP(2,2) inverse.

    Solves, over (x, q, s),

        min  wx (x/X - 1)^2 + ws (s/St - 1)^2
        s.t. q (d1 x + d0) = n2 x^2 + n1 x + n0 + c s
             0 <= alpha_i + beta_i x + gamma_i q <= 1   (i = 1, 2)
             0 <= q <= 1,  0 <= s <= 1,  xlo <= x <= xhi

    which is the program the reference hands to YALMIP ``bmibnb``: x is the
    moment (F1 or B1), q the free marking probability, s the sigma entry S11.

    EXACT, not a local search. For fixed x the equality makes s affine in q,
    so the inner problem is a convex quadratic in q over an interval and its
    minimizer is the unconstrained one (s = St) clamped to that interval. The
    interval ends and the unconstrained minimizer are ratios P(x)/Q(x) with
    deg P <= 2 and deg Q <= 1, so the outer function of x is continuous and
    piecewise smooth, with pieces delimited by the real roots of
    P_i Q_j - P_j Q_i (degree <= 3). On a piece where q sits at an affine bound
    s(x) is a quadratic and the objective a quartic, whose stationary points are
    the roots of a cubic; where q is interior or s sits at a bound the
    objective is wx (x/X - 1)^2 plus a constant, minimized at X. The global
    minimum is therefore attained at one of finitely many candidates, all of
    which are enumerated and evaluated.

    Returns (feasible, objective, x, s).
    """
    D = [d0, d1]
    N = [n0, n1, n2]
    tiny = 1e-14
    feastol_inner = 1e-10

    def evaluate(x: float):
        if not (x >= xlo - feastol_inner * max(1.0, abs(xlo)) and
                x <= xhi + feastol_inner * max(1.0, abs(xhi))):
            return None
        x = min(max(x, xlo), xhi)
        Dx = d0 + d1 * x
        Nx = n0 + x * (n1 + x * n2)
        lo, hi = 0.0, 1.0
        for i in range(2):
            a = alpha[i] + beta[i] * x
            if abs(gamma[i]) <= tiny:
                if a < -feastol_inner or a > 1.0 + feastol_inner:
                    return None
                continue
            u, v = -a / gamma[i], (1.0 - a) / gamma[i]
            lo, hi = max(lo, min(u, v)), min(hi, max(u, v))
        if abs(c) <= tiny:
            # s does not enter the equality: q is pinned, s is free
            if abs(Dx) <= tiny:
                return None
            q = Nx / Dx
            if q < lo - feastol_inner or q > hi + feastol_inner:
                return None
            s = min(max(St, 0.0), 1.0)
        elif abs(Dx) <= tiny:
            # q drops out of the equality: s is pinned, q is free in [lo, hi]
            s = -Nx / c
            if lo > hi + feastol_inner or s < -feastol_inner or s > 1.0 + feastol_inner:
                return None
            s = min(max(s, 0.0), 1.0)
            q = min(max(0.5 * (lo + hi), lo), hi)
        else:
            u, v = Nx / Dx, (Nx + c) / Dx          # q at s = 0 and at s = 1
            lo, hi = max(lo, min(u, v)), min(hi, max(u, v))
            if lo > hi + feastol_inner:
                return None
            q = min(max((Nx + c * St) / Dx, lo), hi)
            s = (q * Dx - Nx) / c
        obj = wx * (x / X - 1.0) ** 2 + ws * (s / St - 1.0) ** 2
        return obj, x, s

    # the rational functions of x that q is compared against: (P, Q)
    funcs = [([0.0], [1.0]), ([1.0], [1.0])]
    affine = [(0.0, 0.0), (1.0, 0.0)]           # q = a + b x for the box ends
    for i in range(2):
        if abs(gamma[i]) > tiny:
            for k in (0.0, 1.0):
                a, b = (k - alpha[i]) / gamma[i], -beta[i] / gamma[i]
                funcs.append(([a, b], [1.0]))
                affine.append((a, b))
    for k in (0.0, 1.0, St):
        funcs.append(([n0 + c * k, n1, n2], D))

    cand = [X, xlo]
    if np.isfinite(xhi):
        cand.append(xhi)
    if abs(d1) > tiny:
        cand.append(-d0 / d1)
    for i in range(2):
        if abs(beta[i]) > tiny:
            cand += [-alpha[i] / beta[i], (1.0 - alpha[i]) / beta[i]]
    for k in (0.0, 1.0):
        cand += _real_roots([n0 + c * k, n1, n2])
    for i in range(len(funcs)):
        for j in range(i + 1, len(funcs)):
            Pi, Qi = funcs[i]
            Pj, Qj = funcs[j]
            cand += _real_roots(_polysub(_polymul(Pi, Qj), _polymul(Pj, Qi)))
    if abs(c) <= tiny:
        for i in range(2):
            for k in (0.0, 1.0):
                # alpha + beta x + gamma N/D = k  <=>  (alpha - k + beta x) D + gamma N = 0
                cand += _real_roots(_polysub(_polymul([alpha[i] - k, beta[i]], D),
                                             [-gamma[i] * v for v in N]))
    else:
        A = ws / St ** 2
        Bw = wx / X ** 2
        for a, b in affine:
            s2 = (b * d1 - n2) / c
            s1 = (a * d1 + b * d0 - n1) / c
            s0 = (a * d0 - n0) / c - St
            cand += _real_roots([A * s1 * s0 - Bw * X,
                                 A * (s1 * s1 + 2.0 * s2 * s0) + Bw,
                                 A * 3.0 * s1 * s2,
                                 A * 2.0 * s2 * s2])

    best = None
    for x in cand:
        if not np.isfinite(x):
            continue
        r = evaluate(x)
        if r is not None and (best is None or r[0] < best[0]):
            best = r
    if best is None:
        return False, float('nan'), float('nan'), float('nan')
    return True, best[0], best[1], best[2]


def _hybrid_repair(coef, X: float, St: float, wx: float, ws: float, M1: float, p0: float,
                   inverse):
    """The reference's ``solve_nonlinear('hybrid')``: trivial vs left vs right.

    ``coef`` is the (alpha, beta, gamma, d0, d1, n0, n1, n2, c) tuple of
    :func:`_bilinear_repair`, ``inverse(x, s)`` the closed form. The left side
    keeps the moment at most M1 - tol, the right side at least M1 + tol, and the
    trivial solution (all markings p, moment M1, sigma p^2) is kept when it
    beats both. An infeasible side scores +inf, so a feasible side is never
    preferred over a better trivial solution merely because the other side is
    infeasible.
    """
    tol = 1e-6
    eobj = wx * (M1 / X - 1.0) ** 2 + ws * (p0 ** 2 / St - 1.0) ** 2
    lfeas, lobj, lx, ls = _bilinear_repair(*coef, X, St, wx, ws, 0.0, M1 - tol)
    rfeas, robj, rx, rs = _bilinear_repair(*coef, X, St, wx, ws, M1 + tol, np.inf)
    lobj = lobj if lfeas else np.inf
    robj = robj if rfeas else np.inf
    if eobj <= lobj and eobj <= robj:
        return p0, p0, p0
    if lobj <= robj:
        return inverse(lx, ls)
    return inverse(rx, rs)


def _fwd(mmap: Sequence[np.ndarray]) -> np.ndarray:
    from line_solver.api.mam.mmap_ops import mmap_forward_moment
    return np.asarray(mmap_forward_moment(list(mmap), [1]), dtype=float).ravel()


def _bwd(mmap: Sequence[np.ndarray]) -> np.ndarray:
    from line_solver.api.mam.mmap_ops import mmap_backward_moment
    return np.asarray(mmap_backward_moment(list(mmap), [1]), dtype=float).ravel()


def _sig(mmap: Sequence[np.ndarray]) -> np.ndarray:
    from line_solver.api.mam.mmap_ops import mmap_sigma
    return np.atleast_2d(np.asarray(mmap_sigma(list(mmap)), dtype=float))


# ---------------------------------------------------------------------------
# forward moment + sigma
# ---------------------------------------------------------------------------

def mamap22_fit_fs_multiclass(map_: Sequence[np.ndarray], p: Sequence[float],
                              F: Sequence[float], S,
                              classWeights: Optional[Sequence[float]] = None,
                              fsWeights: Optional[Sequence[float]] = None,
                              adjust: bool = True
                              ) -> Tuple[List[np.ndarray], np.ndarray, np.ndarray, bool]:
    """Mark a canonical AMAP(2) on its FORWARD moment and its sigma.

    The class probabilities are matched exactly; the forward moments and the
    one-step class transition probabilities as closely as the form allows.

    Args:
        map_: the underlying second-order AMAP as [D0, D1]
        p: the two class probabilities
        F: the two target forward moments
        S: the target class transition matrix; only S[0, 0] enters
        classWeights: per-class weights in the objective (default: unit)
        fsWeights: (forward, sigma) weights (default: unit)
        adjust: repair an infeasible closed form (exact global repair)

    Returns:
        (mmap, fF, fS, exact)
    """
    who = 'Fitting MAMAP(2,2) F+S'
    D0 = np.asarray(map_[0], dtype=float)
    D1 = np.asarray(map_[1], dtype=float)
    form = _canonical_form(D0, D1, who)

    p = np.asarray(p, dtype=float).ravel()
    F = np.asarray(F, dtype=float).ravel()
    S = np.atleast_2d(np.asarray(S, dtype=float))
    if p.size != 2:
        raise ValueError('%s: only two classes supported' % who)
    if F.size != 2:
        raise ValueError('%s: one forward moment per class is required' % who)
    cw = np.ones(2) if classWeights is None else np.asarray(classWeights, float).ravel()
    fw = np.ones(2) if fsWeights is None else np.asarray(fsWeights, float).ravel()

    feastol = 1e-3
    h1 = -1.0 / D0[0, 0]
    h2 = -1.0 / D0[1, 1]
    r1 = D0[0, 1] * h1
    r2 = D1[1, 1] * h2

    def feasible(*qs) -> bool:
        return all(-feastol <= q <= 1.0 + feastol for q in qs)

    # ---- the Poisson perturbation, which keeps the two-state structure ----
    if ((form == 1 and (r1 < DEGENTOL or r2 > 1 - DEGENTOL
                        or abs(h1 - h2 + h2 * r1) < DEGENTOL))
            or (form == 2 and (r2 > 1 - DEGENTOL or abs(h1 - h2 + h2 * r1) < DEGENTOL))):
        if r1 < DEGENTOL:
            r1 = DEGENTOL
        if r2 > 1 - DEGENTOL:
            r2 = 1 - DEGENTOL
        if abs(h1 - h2 + h2 * r1) < DEGENTOL:
            h1 = h2 * (1 - r1) + DEGENTOL
        D0, D1 = _rebuild(h1, h2, r1, r2, form)

    exact = False
    q1 = q2 = q3 = float('nan')

    if form == 2 and r2 < DEGENTOL and abs(1 - r1) < DEGENTOL:
        # DEGENERATE PHASE-TYPE: one degree of freedom, match p only
        q1 = q2 = q3 = p[0]
    elif form == 1 and r2 < DEGENTOL:
        # CANONICAL PHASE-TYPE. The reference delegates to the BACKWARD fitter
        # and has no forward targets for it, so it uses the ordinary mean for
        # both and warns; the warning is raised rather than dropped.
        from line_solver.api.mam.aph2_fitting import aph2_fit_map
        from line_solver.api.mam.map_analysis import map_mean, map_normalize, map_scv
        aph1 = D1.copy()
        aph1[1, 1] = 0.0
        aph = list(map_normalize(D0, aph1))
        if map_scv(aph[0], aph[1]) < 1.0 + DEGENTOL:
            # hypoexponential: the canonical form stops being informative
            aph = aph2_fit_map([D0, D1])
        mean = map_mean(aph[0], aph[1])
        warnings.warn('%s: setting backward moments to ordinary moments, you should try '
                      'to fit B+S' % who, RuntimeWarning, stacklevel=2)
        mmap, _ = maph2m_fit_multiclass(aph, p, np.array([mean, mean]), cw)
        return mmap, _fwd(mmap), _sig(mmap), False
    elif abs(1 - r1) < DEGENTOL:
        # NON-CANONICAL PHASE-TYPE: two degrees of freedom, fit p and F, not S
        def degen_forward(vF1):
            return (p[0],                                          # meaningless here
                    p[0] * (h2 - vF1) / (h1 * (r2 - 1.0)),
                    p[0] * (h1 + h2 - vF1) / (h1 * r2))
        q1, q2, q3 = degen_forward(F[0])
        if not feasible(q1, q2, q3):
            q2_F = -p[0] / (h1 * (r2 - 1.0))
            q2_0 = p[0] * h2 / (h1 * (r2 - 1.0))
            q3_F = -p[0] / (h1 * r2)
            q3_0 = p[0] * (h1 + h2) / (h1 * r2)
            q1, q2, q3 = degen_forward(
                _project_interval([q2_F, q3_F], [q2_0, q3_0], F[0], who))
    elif form == 2 and r2 < DEGENTOL:
        # DEGENERATE CASE FOR gamma < 0: fit F or sigma, whichever weighs more
        if fw[0] > fw[1]:
            def degen_forward2(vF1):
                return (p[0] * (r1 - 2.0) * (h1 + h2 * r1 - vF1)
                        / ((r1 - 1.0) * (h1 - h2 + h2 * r1)),
                        -p[0] * (vF1 - h2) * (r1 - 2.0) / (h1 - h2 + h2 * r1),
                        p[0])                                      # meaningless here
            q1, q2, q3 = degen_forward2(F[0])
            if not feasible(q1, q2, q3):
                q1_F = -p[0] * (r1 - 2.0) / ((r1 - 1.0) * (h1 - h2 + h2 * r1))
                q1_0 = p[0] * (r1 - 2.0) * (h1 + h2 * r1) / ((r1 - 1.0) * (h1 - h2 + h2 * r1))
                q2_F = -p[0] * (r1 - 2.0) / (h1 - h2 + h2 * r1)
                q2_0 = p[0] * (r1 - 2.0) * h2 / (h1 - h2 + h2 * r1)
                q1, q2, q3 = degen_forward2(
                    _project_interval([q1_F, q2_F], [q1_0, q2_0], F[0], who))
        else:
            def degen_transition(vS11):
                # sqrt(p(1)^2 - S11) is COMPLEX above p(1)^2, where the reference's
                # own feasibility test then fails on the real part and sends it to
                # the repair. Report that as "not real" rather than raising, so the
                # repair below is reachable from the same inputs.
                root = p[0] ** 2 - vS11
                s = np.sqrt(max(root, 0.0))
                return (p[0] + s / (r1 - 1.0), p[0] + s, p[0]), root >= 0.0
            (q1, q2, q3), real = degen_transition(S[0, 0])
            if not real or not feasible(q1, q2, q3):
                # The reference states this repair as a YALMIP program, but it is
                # a one-variable convex QP -- minimize (x - S11)^2 over the
                # interval [max(0, p1^2(1-(1-r1)^2), p1^2-(1-p1)^2), p1^2] -- so
                # the projection below IS its global optimum.
                lo = max(0.0, p[0] ** 2 * (1.0 - (1.0 - r1) ** 2),
                         p[0] ** 2 - (1.0 - p[0]) ** 2)
                hi = p[0] ** 2
                if lo > hi:
                    raise ValueError('%s: the sigma repair of the gamma < 0 degeneracy is '
                                     'infeasible for this (p, r1)' % who)
                (q1, q2, q3), _ = degen_transition(min(max(float(S[0, 0]), lo), hi))
    else:
        # FULL FORM: the closed-form inverse, q_free * den(F1) = num(F1) + c S11
        P0 = p[0]
        if form == 1:
            G, U, Y = mamap2m_can1_coefficients(h1, h2, r1, r2)
            # (q1, q3) affine in (F1, q2)
            coef = ((-G[14] * P0 / Y[1], G[12] * P0 / Y[1]),
                    (G[2] * P0 / Y[1], -G[0] * P0 / Y[1]),
                    (-(G[2] * G[13] - G[1] * G[14]) / Y[1], (G[0] * G[13] - G[1] * G[12]) / Y[1]),
                    P0 * U[5], P0 * U[4], U[3] * P0 ** 2, U[1] * P0 ** 2, U[0] * P0 ** 2, U[2])
        else:
            E, V, Z = mamap2m_can2_coefficients(h1, h2, r1, r2)
            # (q1, q2) affine in (F1, q3)
            coef = ((-E[12] * P0 / Z[1], E[11] * P0 / Z[1]),
                    (E[1] * P0 / Z[1], -E[0] * P0 / Z[1]),
                    (-(E[1] * E[13] - E[2] * E[12]) / Z[1], (E[0] * E[13] - E[2] * E[11]) / Z[1]),
                    P0 * V[5], P0 * V[4], V[2] * P0 ** 2, V[1] * P0 ** 2, V[0] * P0 ** 2, V[3])

        def inverse(vF1, vS11):
            alpha, beta, gamma, d0, d1, n0, n1, n2, c = coef
            den = d0 + d1 * vF1
            if abs(den) < DENUMTOL:
                return P0, P0, P0
            qf = (n0 + vF1 * (n1 + vF1 * n2) + c * vS11) / den
            qa = alpha[0] + beta[0] * vF1 + gamma[0] * qf
            qb = alpha[1] + beta[1] * vF1 + gamma[1] * qf
            return (qa, qf, qb) if form == 1 else (qa, qb, qf)

        q1, q2, q3 = inverse(F[0], S[0, 0])
        if feasible(q1, q2, q3):
            exact = True
        elif adjust:
            from line_solver.api.mam.map_analysis import map_mean
            q1, q2, q3 = _hybrid_repair(coef, F[0], S[0, 0], cw[0] * fw[0], cw[0] * fw[1],
                                        map_mean(D0, D1), P0, inverse)

    if adjust and not feasible(q1, q2, q3) and not exact:
        raise ValueError('%s: Feasibility could not be restored: q1 = %e, q2 = %e, q3 = %e'
                         % (who, q1, q2, q3))

    mmap = [D0, D1] + _mark(D1, form, q1, q2, q3)
    return mmap, _fwd(mmap), _sig(mmap), exact


# ---------------------------------------------------------------------------
# backward moment + sigma
# ---------------------------------------------------------------------------

def mamap22_fit_bs_multiclass(map_: Sequence[np.ndarray], p: Sequence[float],
                              B: Sequence[float], S,
                              classWeights: Optional[Sequence[float]] = None,
                              bsWeights: Optional[Sequence[float]] = None,
                              adjust: bool = True
                              ) -> Tuple[List[np.ndarray], np.ndarray, np.ndarray, bool]:
    """Mark a canonical AMAP(2) on its BACKWARD moment and its sigma.

    The twin of :func:`mamap22_fit_fs_multiclass`; only the inverse differs,
    reading the backward block of the coefficient tables (U(7..12), G(10..12),
    Y(3)) where the forward fitter reads U(1..6), G(13..15) and Y(2).

    Args:
        map_: the underlying second-order AMAP as [D0, D1]
        p: the two class probabilities
        B: the two target backward moments
        S: the target class transition matrix; only S[0, 0] enters
        classWeights: per-class weights in the objective (default: unit)
        bsWeights: (backward, sigma) weights (default: unit)
        adjust: repair an infeasible closed form (exact global repair)

    Returns:
        (mmap, fB, fS, exact)
    """
    who = 'Fitting MAMAP(2,2) B+S'
    D0 = np.asarray(map_[0], dtype=float)
    D1 = np.asarray(map_[1], dtype=float)
    form = _canonical_form(D0, D1, who)

    p = np.asarray(p, dtype=float).ravel()
    B = np.asarray(B, dtype=float).ravel()
    S = np.atleast_2d(np.asarray(S, dtype=float))
    if p.size != 2:
        raise ValueError('%s: fitting backward and transition probabilities only supports '
                         'two classes' % who)
    if B.size != 2:
        raise ValueError('%s: one backward moment per class is required' % who)
    cw = np.ones(2) if classWeights is None else np.asarray(classWeights, float).ravel()
    bw = np.ones(2) if bsWeights is None else np.asarray(bsWeights, float).ravel()

    feastol = 1e-4
    h1 = -1.0 / D0[0, 0]
    h2 = -1.0 / D0[1, 1]
    r1 = D0[0, 1] * h1
    r2 = D1[1, 1] * h2

    def feasible(*qs) -> bool:
        return all(-feastol <= q <= 1.0 + feastol for q in qs)

    # ---- the Poisson perturbation ----------------------------------------
    if ((form == 1 and (r1 < DEGENTOL or r2 > 1 - DEGENTOL
                        or abs(h2 - h1 * r2) < DEGENTOL))
            or (form == 2 and (r2 > 1 - DEGENTOL
                               or abs(h1 - h2 - h1 * r1 + h1 * r1 * r2) < DEGENTOL))):
        if r1 < DEGENTOL:
            r1 = DEGENTOL
        if r2 > 1 - DEGENTOL:
            r2 = 1 - DEGENTOL
        if form == 1 and abs(h2 - h1 * r2) < DEGENTOL:
            h2 = h1 * r2 + DEGENTOL
        if form == 2 and abs(h1 - h2 - h1 * r1 + h1 * r1 * r2) < DEGENTOL:
            h1 = (h2 + DEGENTOL) / (1.0 - r1 + r1 * r2)
        D0, D1 = _rebuild(h1, h2, r1, r2, form)

    exact = False
    q1 = q2 = q3 = float('nan')

    if form == 2 and r2 < DEGENTOL and abs(1 - r1) < DEGENTOL:
        # DEGENERATE PHASE-TYPE: only the class probabilities are identifiable
        q1 = q2 = q3 = p[0]
    elif form == 1 and r2 < DEGENTOL:
        # CANONICAL PHASE-TYPE: the problem IS the MAPH fit
        from line_solver.api.mam.map_analysis import map_normalize
        aph1 = D1.copy()
        aph1[1, 1] = 0.0
        aph = list(map_normalize(D0, aph1))
        mmap, _ = maph2m_fit_multiclass(aph, p, B, cw)
        return mmap, _bwd(mmap), _sig(mmap), False
    elif abs(1 - r1) < DEGENTOL:
        # NON-CANONICAL PHASE-TYPE: refit the timing as an APH(2), then mark it
        from line_solver.api.mam.aph2_fitting import aph2_fit_map
        aph = aph2_fit_map([D0, D1])
        mmap, _ = maph2m_fit_multiclass(aph, p, B, cw)
        return mmap, _bwd(mmap), _sig(mmap), False
    elif form == 2 and r2 < DEGENTOL:
        # DEGENERATE CASE FOR gamma < 0: fit B or sigma, whichever weighs more
        if bw[0] > bw[1]:
            def degen_backward(vB1):
                return ((p[0] * (r1 - 2.0) * (h2 - vB1 + h1 * r1))
                        / ((r1 - 1.0) * (h2 - h1 + h1 * r1)),
                        -(p[0] * (vB1 - h1) * (r1 - 2.0)) / (h2 - h1 + h1 * r1),
                        p[0])                                      # meaningless here
            q1, q2, q3 = degen_backward(B[0])
            if not feasible(q1, q2, q3):
                q1_B = -p[0] * (r1 - 2.0) / ((r1 - 1.0) * (h2 - h1 + h1 * r1))
                q1_0 = p[0] * (r1 - 2.0) * (h2 + h1 * r1) / ((r1 - 1.0) * (h2 - h1 + h1 * r1))
                q2_B = -p[0] * (r1 - 2.0) / (h2 - h1 + h1 * r1)
                q2_0 = p[0] * (r1 - 2.0) * h1 / (h2 - h1 + h1 * r1)
                q1, q2, q3 = degen_backward(
                    _project_interval([q1_B, q2_B], [q1_0, q2_0], B[0], who))
        else:
            def degen_transition(vS11):
                # sqrt(p(1)^2 - S11) is COMPLEX above p(1)^2, where the reference's
                # own feasibility test then fails on the real part and sends it to
                # the repair. Report that as "not real" rather than raising, so the
                # repair below is reachable from the same inputs.
                root = p[0] ** 2 - vS11
                s = np.sqrt(max(root, 0.0))
                return (p[0] + s / (r1 - 1.0), p[0] + s, p[0]), root >= 0.0
            (q1, q2, q3), real = degen_transition(S[0, 0])
            if not real or not feasible(q1, q2, q3):
                safetytol = 1e-10
                q1lb = p[0] ** 2 * (1.0 - (1.0 - r1) ** 2)
                q2ub = p[0] ** 2 - (1.0 - p[0]) ** 2
                s11 = float(S[0, 0])
                if s11 <= q1lb:
                    s11 = q1lb + safetytol
                elif s11 >= q2ub:
                    s11 = q2ub - safetytol
                (q1, q2, q3), _ = degen_transition(s11)
    else:
        # FULL FORM: the closed-form inverse, q_free * den(B1) = num(B1) + c S11
        P0 = p[0]
        if form == 1:
            G, U, Y = mamap2m_can1_coefficients(h1, h2, r1, r2)
            # (q1, q3) affine in (B1, q2)
            coef = ((-G[11] * P0 / Y[2], G[9] * P0 / Y[2]),
                    (G[2] * P0 / Y[2], -G[0] * P0 / Y[2]),
                    (-(G[2] * G[10] - G[1] * G[11]) / Y[2], (G[0] * G[10] - G[1] * G[9]) / Y[2]),
                    P0 * U[11], P0 * U[10], U[9] * P0 ** 2, U[7] * P0 ** 2, U[6] * P0 ** 2, U[8])
        else:
            E, V, Z = mamap2m_can2_coefficients(h1, h2, r1, r2)
            # (q1, q2) affine in (B1, q3)
            coef = ((E[9] * P0 / Z[2], -E[8] * P0 / Z[2]),
                    (-E[1] * P0 / Z[2], E[0] * P0 / Z[2]),
                    ((E[1] * E[10] - E[2] * E[9]) / Z[2], -(E[0] * E[10] - E[2] * E[8]) / Z[2]),
                    P0 * V[11], P0 * V[10], V[8] * P0 ** 2, V[7] * P0 ** 2, V[6] * P0 ** 2, V[9])

        def inverse(vB1, vS11):
            alpha, beta, gamma, d0, d1, n0, n1, n2, c = coef
            den = d0 + d1 * vB1
            if abs(den) < DENUMTOL:
                return P0, P0, P0
            qf = (n0 + vB1 * (n1 + vB1 * n2) + c * vS11) / den
            qa = alpha[0] + beta[0] * vB1 + gamma[0] * qf
            qb = alpha[1] + beta[1] * vB1 + gamma[1] * qf
            return (qa, qf, qb) if form == 1 else (qa, qb, qf)

        q1, q2, q3 = inverse(B[0], S[0, 0])
        if feasible(q1, q2, q3):
            exact = True
        elif adjust:
            from line_solver.api.mam.map_analysis import map_mean
            q1, q2, q3 = _hybrid_repair(coef, B[0], S[0, 0], cw[0] * bw[0], cw[0] * bw[1],
                                        map_mean(D0, D1), P0, inverse)

    if adjust and not feasible(q1, q2, q3) and not exact:
        raise ValueError('%s: Feasibility could not be restored' % who)

    mmap = [D0, D1] + _mark(D1, form, q1, q2, q3)
    return mmap, _bwd(mmap), _sig(mmap), exact


# ---------------------------------------------------------------------------
# drivers over every AMAP(2) form
# ---------------------------------------------------------------------------

def _amap2_forms(M1: float, M2: float, M3: float, GAMMA: float, P: np.ndarray):
    """The candidate AMAP(2) forms, or a marked Poisson when none is second order.

    Returns (maps, poisson): exactly one of the two is not None. When the moment
    set admits only a one-state process the reference perturbs M2 and M3 just
    above the exponential to recover a two-state form, and falls back to a
    marked Poisson only if that also fails.
    """
    _, maps = amap2_fit_gamma(M1, M2, M3, GAMMA)
    if len(maps) == 1 and np.asarray(maps[0][0]).shape[0] == 1:
        M2a = M2 * (1 + 1e-4)
        M3a = M3 * (M2a / M2) ** 1.5
        maps2 = amap2_fitall_gamma(M1, M2a, M3a, GAMMA)
        if maps2:
            return [_map_repair(x[0], x[1]) for x in maps2], None
        D0 = np.asarray(maps[0][0], float)
        D1 = np.asarray(maps[0][1], float)
        return None, [D0.copy(), D1.copy()] + [D1 * P[c] for c in range(P.size)]
    return maps, None


def mamap22_fit_gamma_fs(M1: float, M2: float, M3: float, GAMMA: float,
                         P: Sequence[float], F: Sequence[float], S
                         ) -> List[np.ndarray]:
    """MAMAP(2,2) matching the moments and gamma, p exactly, and F and sigma
    approximately. Fits over every AMAP(2) form and keeps the closest."""
    P = np.asarray(P, float).ravel()
    F = np.asarray(F, float).ravel()
    S = np.atleast_2d(np.asarray(S, float))

    maps, poisson = _amap2_forms(M1, M2, M3, GAMMA, P)
    if poisson is not None:
        return poisson

    best, best_err = None, np.inf
    for m in maps:
        # the reference lets a failing form raise rather than skipping it
        mmap, fF, fS, _ = mamap22_fit_fs_multiclass(m, P, F, S)
        # the reference scores on the FIRST class alone: fF(1) and fS(1,1)
        err = (fF[0] / F[0] - 1) ** 2 + (fS[0, 0] / S[0, 0] - 1) ** 2
        if err < best_err:
            best, best_err = mmap, err
    if best is None:
        raise ValueError('mamap22_fit_gamma_fs: no AMAP(2) form admits a feasible '
                         'forward-plus-sigma marking for these targets')
    return best


def mamap22_fit_gamma_bs(M1: float, M2: float, M3: float, GAMMA: float,
                         P: Sequence[float], B: Sequence[float], S
                         ) -> List[np.ndarray]:
    """MAMAP(2,2) matching the moments and gamma, p exactly, and B and sigma
    approximately. Fits over every AMAP(2) form and keeps the closest."""
    P = np.asarray(P, float).ravel()
    B = np.asarray(B, float).ravel()
    S = np.atleast_2d(np.asarray(S, float))

    maps, poisson = _amap2_forms(M1, M2, M3, GAMMA, P)
    if poisson is not None:
        return poisson

    best, best_err = None, np.inf
    for m in maps:
        # the reference lets a failing form raise rather than skipping it
        mmap, fB, fS, _ = mamap22_fit_bs_multiclass(m, P, B, S)
        err = (fB[0] / B[0] - 1) ** 2 + (fS[0, 0] / S[0, 0] - 1) ** 2
        if err < best_err:
            best, best_err = mmap, err
    if best is None:
        raise ValueError('mamap22_fit_gamma_bs: no AMAP(2) form admits a feasible '
                         'backward-plus-sigma marking for these targets')
    return best


def _mmap_characteristics(mmap: Sequence[np.ndarray]):
    from line_solver.api.mam.map_analysis import map_gamma, map_moment
    from line_solver.api.mam.mmap_ops import mmap_pc
    D0 = np.asarray(mmap[0], float)
    D1 = np.asarray(mmap[1], float)
    return (map_moment(D0, D1, 1), map_moment(D0, D1, 2), map_moment(D0, D1, 3),
            map_gamma(D0, D1), np.asarray(mmap_pc(list(mmap)), float).ravel())


def mamap22_fit_gamma_fs_mmap(mmap: Sequence[np.ndarray]) -> List[np.ndarray]:
    """:func:`mamap22_fit_gamma_fs` driven from an MMAP[2] of arbitrary order."""
    M1, M2, M3, GAMMA, P = _mmap_characteristics(mmap)
    return mamap22_fit_gamma_fs(M1, M2, M3, GAMMA, P, _fwd(mmap), _sig(mmap))


def mamap22_fit_gamma_bs_mmap(mmap: Sequence[np.ndarray]) -> List[np.ndarray]:
    """:func:`mamap22_fit_gamma_bs` driven from an MMAP[2] of arbitrary order."""
    M1, M2, M3, GAMMA, P = _mmap_characteristics(mmap)
    return mamap22_fit_gamma_bs(M1, M2, M3, GAMMA, P, _bwd(mmap), _sig(mmap))


def _trace_characteristics(T: Sequence[float], A: Sequence[int]):
    from line_solver.api.trace.trace_analysis import mtrace_pc, trace_gamma
    T = np.asarray(T, dtype=float).ravel()
    A = np.asarray(A).ravel()
    if T.size == 0 or T.size != A.size:
        raise ValueError('the trace and its labels must agree in length')
    gamma = np.asarray(trace_gamma(T), dtype=float).ravel()
    return (float(np.mean(T)), float(np.mean(T ** 2)), float(np.mean(T ** 3)),
            float(gamma[0]) if gamma.size else 0.0,
            np.asarray(mtrace_pc(T, A), dtype=float).ravel(), T, A)


def mamap22_fit_gamma_fs_trace(T: Sequence[float], C: Sequence[int]) -> List[np.ndarray]:
    """:func:`mamap22_fit_gamma_fs` driven from a marked trace."""
    from line_solver.api.trace.trace_analysis import mtrace_forward_moment, mtrace_sigma
    M1, M2, M3, GAMMA, P, T, C = _trace_characteristics(T, C)
    F = np.asarray(mtrace_forward_moment(T, C, [1]), dtype=float).ravel()
    S = np.atleast_2d(np.asarray(mtrace_sigma(T, C), dtype=float))
    return mamap22_fit_gamma_fs(M1, M2, M3, GAMMA, P, F, S)


def mamap22_fit_gamma_bs_trace(T: Sequence[float], A: Sequence[int]) -> List[np.ndarray]:
    """:func:`mamap22_fit_gamma_bs` driven from a marked trace."""
    from line_solver.api.trace.trace_analysis import mtrace_backward_moment, mtrace_sigma
    M1, M2, M3, GAMMA, P, T, A = _trace_characteristics(T, A)
    B = np.asarray(mtrace_backward_moment(T, A, [1]), dtype=float).ravel()
    S = np.atleast_2d(np.asarray(mtrace_sigma(T, A), dtype=float))
    return mamap22_fit_gamma_bs(M1, M2, M3, GAMMA, P, B, S)

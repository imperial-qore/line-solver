"""
Semi-Markov stage laws: cumulative incidence functions, embedded jump chain and
mean holding time of one environment stage whose transitions have general laws.

Native Python port of MATLAB smp_stage_cif.m and smp_stage_quad.m. The grid of
smp_stage_quad is shared by all four codebases, so the four agree to rounding.

Reference: A. Asanjarani, B. Liquet, Y. Nazarathy, Estimation of semi-Markov
multi-state models: a comparison of the sojourn times and transition
intensities approaches, arXiv:2005.14462 (2020), Eqs. (7), (9), (12).
"""

import numpy as np

from line_solver.api.io.errors import make_line_error

__all__ = ['smp_stage_cif', 'smp_stage_quad', 'smp_cdf_row']


def _vector_cdf_classes():
    from line_solver.distributions.continuous import Exp, Det, Uniform, Weibull, Gamma, Lognormal
    return (Exp, Det, Uniform, Weibull, Gamma, Lognormal)


def smp_cdf_row(d, t):
    """The law D's CDF on the instants T as a 1-D array, clamped to [0, 1].

    The laws whose evalCDF is elementwise take the whole grid in one call; any
    other law is evaluated point by point through its scalar evalCDF."""
    t = np.asarray(t, dtype=float).ravel()
    if isinstance(d, _vector_cdf_classes()):
        Fv = np.asarray(d.evalCDF(t), dtype=float).ravel()
    else:
        Fv = np.array([float(d.evalCDF(float(ti))) for ti in t])
    if Fv.size != t.size:
        raise make_line_error('smp_stage_cif: %s.evalCDF did not return one value per instant.'
                              % type(d).__name__, 'LINE:input:Model')
    return np.minimum(np.maximum(Fv, 0.0), 1.0)


def smp_stage_cif(arcs, probs, t):
    """Cumulative incidence functions C (E x nt) and holding-time CDF Fhold (nt) of one stage.

    ARCS is a list of E laws, None where there is no arc. PROBS selects how they combine:
      None   COMPETING arcs: each a latent clock started on entry, the first to ring picks the
             destination (Approach II): CIF_h(t) = int_0^t prod_{k!=h}(1-F_k(s)) dF_h(s),
             Fhold(t) = 1 - prod_k (1-F_k(t)).
      array  KERNEL arcs: the destination is drawn on entry with probability PROBS[h], then the
             sojourn follows ARCS[h] (Approach I): CIF_h = PROBS[h] F_h, Fhold = sum_h PROBS[h] F_h.
    The competing integral is a Stieltjes sum with the survival of the other clocks at each
    interval's midpoint; when T[0] > 0 the stretch [0, T[0]] is summed on 200 intervals of its own.
    """
    E = len(arcs)
    t = np.asarray(t, dtype=float).ravel()
    nt = t.size
    C = np.zeros((E, nt))
    Fhold = np.zeros(nt)
    live = [h for h in range(E) if arcs[h] is not None]
    if nt == 0 or not live:
        return C, Fhold
    if probs is not None:
        for h in live:
            Fh = smp_cdf_row(arcs[h], t)
            C[h, :] = probs[h] * Fh
            Fhold = Fhold + probs[h] * Fh
        return C, Fhold
    npre = 0
    g = t
    if t[0] > 0:
        pre = np.linspace(0.0, t[0], 201)
        g = np.concatenate([pre[:-1], t])
        npre = 200
    ng = g.size
    L = len(live)
    F = np.zeros((L, ng))
    Fm = np.zeros((L, ng - 1))
    gm = (g[:-1] + g[1:]) / 2.0
    for k in range(L):
        F[k, :] = smp_cdf_row(arcs[live[k]], g)
        Fm[k, :] = smp_cdf_row(arcs[live[k]], gm)
    Cg = np.zeros((L, ng))
    for k in range(L):
        others = [j for j in range(L) if j != k]
        Sother = np.prod(1.0 - Fm[others, :], axis=0) if others else np.ones(ng - 1)
        Cg[k, 1:] = np.cumsum(np.diff(F[k, :]) * Sother)
    C[live, :] = Cg[:, npre:]
    Fhold = 1.0 - np.prod(1.0 - F[:, npre:], axis=0)
    return C, Fhold


def _survival(arcs, live, t):
    s = 1.0
    for k in live:
        s = s * (1.0 - float(smp_cdf_row(arcs[k], [t])[0]))
    return s


def smp_stage_quad(arcs, probs):
    """Embedded jump probabilities P (E), mean holding time m and support end U of one stage.

    A kernel stage needs no quadrature: P = PROBS and m = sum_h PROBS[h] E[ARCS[h]]. A competing
    stage has P[h] = CIF_h(Inf) and m = int_0^Inf prod_k (1-F_k(t)) dt, summed on the grid every
    codebase shares: U starts at the largest arc mean and doubles until the joint survival is at
    most 1e-12 or U reaches 1e8 times that mean; the grid is 20001 points on [0, U] joined with
    4001 points on [0, min(U, 40 E[ARCS[k]])] and the instant min(E[ARCS[k]], U) for every arc;
    P sums the Stieltjes increments and is renormalized to 1, and m is Simpson's rule per interval.
    Every arc must have a finite positive mean.
    """
    E = len(arcs)
    P = np.zeros(E)
    live = [h for h in range(E) if arcs[h] is not None]
    if not live:
        return P, 0.0, 0.0
    mu = np.zeros(len(live))
    for k, h in enumerate(live):
        mu[k] = float(arcs[h].getMean())
        if not (np.isfinite(mu[k]) and mu[k] > 0):
            raise make_line_error('smp_stage_quad: The %s law of the transition to stage %d has mean %g: a semi-Markov stage '
                                  'needs every transition law to have a finite positive mean.'
                                  % (type(arcs[h]).__name__, h + 1, mu[k]), 'LINE:input:Model')
    if probs is not None:
        probs = np.asarray(probs, dtype=float)
        P[live] = probs[live]
        m = float(np.sum(probs[live] * mu))
        return P, m, float(np.max(mu))
    mumax = float(np.max(mu))
    U = mumax
    while _survival(arcs, live, U) > 1e-12 and U < 1e8 * mumax:
        U = 2.0 * U
    parts = [np.linspace(0.0, U, 20001)]
    for k in range(len(live)):
        parts.append(np.linspace(0.0, min(U, 40.0 * mu[k]), 4001))
        parts.append(np.array([min(mu[k], U)]))
    g = np.unique(np.concatenate(parts))
    C, Fh = smp_stage_cif(arcs, None, g)
    P = C[:, -1].copy()
    tot = float(np.sum(P))
    if tot > 0:
        P = P / tot
    S = 1.0 - Fh
    gm = (g[:-1] + g[1:]) / 2.0
    _, Fm = smp_stage_cif(arcs, None, gm)
    Sm = 1.0 - Fm
    m = float(np.sum((S[:-1] + 4.0 * Sm + S[1:]) * np.diff(g)) / 6.0)
    return P, m, U

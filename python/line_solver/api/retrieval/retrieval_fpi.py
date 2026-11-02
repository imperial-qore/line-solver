"""Fixed-point (FPI) approximation of delayed-hit cache metrics.

Native-Python port of retrieval_fpi.m / Retrieval_fpi.java (paper Sec. "Fixed-Point
Heuristic", eqs. theta/xi/pi/pi_0/phi_FPI). Starting from the cache without delayed
hits (pi^[0] from cache_xi_fp, phi^[0] = 0), iteration t -> t+1 is

    F(s,i)  = 1 + sum_{k!=i} phi_{s,k}                                  (s = 1..r PS stations)
    D_i     = 1 + lambda_i eta_{0,i} + sum_s lambda_i eta_{s,i} F(s,i)
    theta   = gamma / D
    xi      : m_j = sum_i theta_ij xi_j / (1 + sum_l theta_il xi_l), solved jointly by cache_xi_fp(theta, m)
    A_i     = 1 / (1 + sum_l theta_il xi_l)
    pi_ij   = theta_ij xi_j A_i,   pi_i0 = A_i / D_i
    phi_0i  = A_i lambda_i eta_{0,i} / D_i,   phi_si = A_i lambda_i eta_{s,i} F(s,i) / D_i

so every iterate satisfies sum_i pi_ij = m_j and pi_i0 + sum_s phi_si + sum_j pi_ij = 1.
With no PS station (r == 0) D does not depend on phi and one pass is the fixed point.
"""
import numpy as np

from line_solver.api.cache.miss import cache_xi_fp
from line_solver.api.io.logging import line_warning


def _reldiff(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    denom = np.max(np.abs(b)) if b.size else 0.0
    if denom == 0:
        denom = 1.0
    return np.max(np.abs(a - b)) / denom if a.size else 0.0


def retrieval_fpi(m, lambda_, eta, gamma, max_iter=1000, tol=1e-6):
    """Return (pmiss (n,), phit (h,n), pdh (r+1,n))."""
    m = np.asarray(m, dtype=float).ravel()
    lambda_ = np.asarray(lambda_, dtype=float).ravel()
    eta = np.asarray(eta, dtype=float)
    gamma = np.asarray(gamma, dtype=float)
    n = len(lambda_)
    h = len(m)
    r = eta.shape[1] - 1
    eta0 = eta[:, 0]
    etaPS = eta[:, 1:]

    # Start from the cache WITHOUT delayed hits (paper: phi^[0] = 0, sum_i pi_ij^[0] = m_j).
    _, _, pijc, _ = cache_xi_fp(gamma, m)
    pij = np.asarray(pijc, dtype=float).T
    pi0 = 1 - pij.sum(axis=0)
    phi = np.zeros((r + 1, n))

    for t in range(1, max_iter + 1):
        F = np.ones((r, n))
        for s in range(r):
            phis = phi[s + 1, :]
            F[s, :] = 1 + (phis.sum() - phis)
        D = 1 + lambda_ * eta0
        for s in range(r):
            D = D + lambda_ * etaPS[:, s] * F[s, :]
        theta = gamma / D[:, None]
        # xi solves m_j = sum_i theta_ij xi_j / (1 + sum_l theta_il xi_l) JOINTLY: the no-delay cache fixed point
        # with gamma := theta, so every iterate is feasible (sum_i pi_ij = m_j).
        xi, _, _, _ = cache_xi_fp(theta, m)
        txi = theta * np.asarray(xi, dtype=float)[None, :]
        A = 1.0 / (1 + txi.sum(axis=1))
        pij_new = (txi * A[:, None]).T
        pi0_new = A / D
        phi_new = np.zeros((r + 1, n))
        phi_new[0, :] = A * lambda_ * eta0 / D
        for s in range(r):
            phi_new[s + 1, :] = A * lambda_ * etaPS[:, s] * F[s, :] / D
        delta = max(_reldiff(pi0_new, pi0), _reldiff(pij_new, pij), _reldiff(phi_new, phi))
        pij, pi0, phi = pij_new, pi0_new, phi_new
        if not np.isfinite(delta):
            line_warning('retrieval_fpi', 'FPI diverged (non-finite iterate) at iteration %d.', t)
            break
        if r == 0:
            # Without a PS station D does not depend on phi, so one pass is the fixed point.
            break
        if delta < tol:
            break
        if t == max_iter:
            line_warning('retrieval_fpi', 'FPI did not converge within %d iterations (last rel. change %.2e).',
                         max_iter, delta)
    return pi0, pij, phi

"""
Singular Perturbation Method (SPM) for Cache Analysis.

Native Python implementations of SPM techniques for cache system analysis
using partial differential equation methods. Provides numerical solutions
for cache performance in high-dimensional parameter spaces.

References:
    Gast, N. and Van Houdt, B., "Transient and Steady-state Regime of a
    Family of List-based Cache Replacement Algorithms." SIGMETRICS 2015.
"""

import numpy as np
from typing import Optional
from scipy import special
from typing import Tuple

from line_solver.api.io.errors import LineInputError


def cache_xi_iter(gamma: np.ndarray, m: np.ndarray,
                  xi0: Optional[np.ndarray] = None,
                  tol: float = 1e-12, max_iter: int = 1000) -> np.ndarray:
    """
    Compute cache xi terms using iterative method from Gast-van Houdt.

    Calculates the xi values which are important for understanding
    the distribution of items in the cache. The algorithm assumes that the
    access factors are monotone with the list index.

    Args:
        gamma: Cache access factors matrix (n x h).
        m: Cache capacity vector (h,).
        xi0: Optional initial multipliers (h,), e.g. those of a neighbouring
            instance (MATLAB's third argument). They seed the sweep and do not
            move the fixed point; None means the cold start z = 1.
        tol: Convergence tolerance (default: 1e-12).
        max_iter: Maximum iterations (default: 1000).

    Returns:
        Vector of xi values (h,).
    """
    gamma = np.asarray(gamma, dtype=np.float64)
    m = np.asarray(m, dtype=np.float64).ravel()

    n = gamma.shape[0]  # Number of items
    h = len(m)  # Number of cache levels

    # Normalize capacity
    f = m / n

    # Build pp matrix (h+1 x n)
    # pp[0, :] = ones, pp[j+1, :] = gamma[:, j]
    pp = np.zeros((h + 1, n))
    pp[0, :] = 1.0
    for i in range(h):
        pp[i + 1, :] = gamma[:, i]

    z_old = np.zeros(h + 1)
    z = np.ones(h + 1)
    if xi0 is not None and np.size(xi0) > 0:
        xi0 = np.asarray(xi0, dtype=np.float64).ravel()
        if xi0.size != h or not np.all(np.isfinite(xi0)) or np.any(xi0 < 0):
            raise LineInputError(
                "cache_xi_iter: xi0 must be a finite, nonnegative vector with one entry per list.",
                error_id='LINE:input:Argument')
        z[1:] = xi0  # warm start: seeds the sweep, the fixed point is unchanged

    iteration = 0
    while np.max(np.abs(z - z_old)) > tol * np.max(np.abs(z_old)) and iteration < max_iter:
        z_old = z.copy()

        temp = n * (z @ pp)  # Element-wise: n * sum_j z[j] * pp[j, :]

        for i in range(h):
            # a = temp - n * z[i+1] * pp[i+1, :]
            a = temp - n * z[i + 1] * pp[i + 1, :]

            # Fi = sum_k (pp[i+1, k] / (n * pp[i+1, k] + a[k]))
            denom = n * pp[i + 1, :] + a
            denom = np.where(np.abs(denom) < 1e-14, 1e-14, denom)
            Fi = np.sum(pp[i + 1, :] / denom)

            # Bisection to find z[i+1]
            if Fi > f[i]:
                zi_min = 0.0
                zi_max = 1.0
            else:
                zi_min = 1.0
                zi_max = 2.0
                # Expand search range with safety limit to prevent infinite loop
                expand_iter = 0
                max_expand = 100  # Prevent infinite loop if condition never met
                while expand_iter < max_expand:
                    denom_test = n * zi_max * pp[i + 1, :] + a
                    denom_test = np.where(np.abs(denom_test) < 1e-14, 1e-14, denom_test)
                    Fi_test = np.sum(zi_max * pp[i + 1, :] / denom_test)
                    if Fi_test >= f[i] or not np.isfinite(Fi_test) or not np.isfinite(f[i]):
                        break
                    zi_min = zi_max
                    zi_max *= 2
                    expand_iter += 1

            # Bisection search
            for _ in range(50):
                zi = (zi_min + zi_max) / 2
                z[i + 1] = zi
                denom_zi = n * zi * pp[i + 1, :] + a
                denom_zi = np.where(np.abs(denom_zi) < 1e-14, 1e-14, denom_zi)
                Fi_zi = np.sum(zi * pp[i + 1, :] / denom_zi)
                if Fi_zi < f[i]:
                    zi_min = zi
                else:
                    zi_max = zi

        iteration += 1

    # Return xi values (without the first element)
    return z[1:]


def cache_spm(gamma: np.ndarray, m: np.ndarray,
              xi0: Optional[np.ndarray] = None
              ) -> Tuple[float, float, np.ndarray]:
    """
    Approximate the normalizing constant using SPM method.

    Computes the normalizing constant of the cache steady state distribution
    using the singular perturbation method (also known as ray integration).

    Args:
        gamma: Cache access factors matrix (n x h).
        m: Cache capacity vector (h,).
        xi0: Optional initial multipliers (h,), indexed like m: the warm
            start of cache_xi_iter. They do not move the saddle point.

    Returns:
        Tuple of (Z, lZ, xi) where:
            - Z: Approximated normalizing constant
            - lZ: Log of normalizing constant
            - xi: Xi terms vector
    """
    from .erec import cache_erec

    gamma = np.asarray(gamma, dtype=np.float64)
    m = np.asarray(m, dtype=np.float64).ravel()

    # Filter out items with zero access
    row_sums = np.sum(gamma, axis=1)
    keep_rows = row_sums > 0
    gamma = gamma[keep_rows, :]

    h = len(m)  # Number of cache levels
    n = gamma.shape[0]  # Number of items
    mt = np.sum(m)  # Total capacity

    if n == mt:
        # Degenerate saddle: every item is cached, so the capacity equations force
        # every multiplier to infinity and cache_xi_iter cannot converge. Take Z
        # from the exact recursion and report the limit, rather than iterating.
        print("Warning: Number of items equals the cache capacity.")
        Z = float(cache_erec(gamma, m))
        return Z, float(np.log(Z)), np.full(h, np.inf)

    # A list with no capacity has xi=0, which is a boundary of the Laplace integral
    # rather than a direction of it, so it must leave the expansion: kept, its
    # -sum_l log(sqrt(xi_l)) prefactor diverges and Z comes out far too large.
    # Dropping it is exact, since setting z_l=0 in the generating function removes
    # list l from E(m) and prod_l m_l! is unchanged because 0!=1.
    keep = np.flatnonzero(m > 0)
    hk = len(keep)
    xi = np.zeros(h)  # dropped lists keep xi = 0
    if hk == 0:
        return 1.0, 0.0, xi  # E(0)=1 and prod_l m_l!=1

    gk = gamma[:, keep]
    mk = m[keep]

    # Compute xi terms
    if xi0 is None or np.size(xi0) == 0:
        xik = cache_xi_iter(gk, mk)
    else:
        # xi0 is indexed like m (one entry per list), so it is cut to the kept lists
        xi0 = np.asarray(xi0, dtype=np.float64).ravel()
        if xi0.size != h:
            raise LineInputError("cache_spm: xi0 must have one entry per list.",
                                 error_id='LINE:input:Argument')
        xik = cache_xi_iter(gk, mk, xi0[keep])
    xi[keep] = xik

    # Compute S_k = sum_l gamma[k, l] * xi[l]
    S = gk @ xik  # Shape: (n,)

    # Compute phi = sum_k log(1 + S_k) - sum_l m_l * log(xi_l)
    phi = np.sum(np.log(1 + S)) - np.sum(mk * np.log(xik))

    # Compute matrix C for determinant
    delta = np.eye(hk)
    C = np.zeros((hk, hk))

    for j in range(hk):
        for l in range(hk):
            # C1 = sum_k gamma[k, j] / (1 + S_k)
            C1 = np.sum(gk[:, j] / (1 + S))

            # C2 = sum_k gamma[k, j] * gamma[k, l] / (1 + S_k)^2
            C2 = np.sum(gk[:, j] * gk[:, l] / (1 + S)**2)

            C[j, l] = delta[j, l] * C1 - xik[j] * C2

    # Compute Z using the formula (matching MATLAB: lZ=real(lZ) to handle roundoff)
    det_C = np.linalg.det(C)

    # Log of Z
    lZ = (-hk * np.log(np.sqrt(2 * np.pi)) + phi +
          np.sum(special.gammaln(mk + 1)) -  # log of m!
          np.sum(0.5 * np.log(xik)) -
          0.5 * np.log(det_C + 0j))  # +0j to handle negative det via complex log
    lZ = np.real(lZ)  # Remove small imaginary parts from roundoff (MATLAB: lZ=real(lZ))

    # Z
    Z = np.exp(lZ)

    return Z, lZ, xi


def cache_prob_spm(gamma: np.ndarray, m: np.ndarray,
                   lE: Optional[float] = None) -> np.ndarray:
    """
    Compute cache hit/miss probabilities using the saddle-point method (SPM).

    Port of cache_prob_spm.m: the hit probability of item i in list j is the
    ratio of normalising constants::

        prob(i,1+j) = m(j) * gamma(i,j) * exp(lE_i - lE)

    where lE_i is the log normalising constant of the system without item i
    and with list j reduced by one slot, and the miss column is
    ``prob(i,0) = |1 - sum_j prob(i,1+j)|``.

    Args:
        gamma: Cache access factors matrix (n x h).
        m: Cache capacity vector (h,).
        lE: Optional pre-computed log normalising constant of (gamma, m).

    Returns:
        Matrix (n x h+1): column 0 miss probabilities, columns 1..h hit
        probabilities per list.
    """
    gamma = np.asarray(gamma, dtype=np.float64)
    m = np.asarray(m, dtype=np.float64).ravel()

    n = gamma.shape[0]
    h = gamma.shape[1]

    if lE is None:
        _, lE, _ = cache_spm(gamma, m)

    prob = np.zeros((n, h + 1))
    for i in range(n):
        others = [k for k in range(n) if k != i]
        for j in range(h):
            m_oner = m.copy()
            m_oner[j] = m_oner[j] - 1
            _, lEi, _ = cache_spm(gamma[others, :], m_oner)
            prob[i, 1 + j] = m[j] * gamma[i, j] * np.exp(lEi - lE)
        prob[i, 0] = abs(1 - np.sum(prob[i, 1:]))

    return prob


def cache_prob_fpi(gamma: np.ndarray, m: np.ndarray,
                   tol: float = 1e-8, max_iter: int = 1000) -> np.ndarray:
    """
    Compute cache hit probabilities using fixed point iteration (FPI method).

    Matches MATLAB cache_prob_fpi: Uses fixed point iteration to compute
    cache hit probability distribution.

    Args:
        gamma: Cache access factors matrix (n x h).
        m: Cache capacity vector (h,).
        tol: Convergence tolerance (unused, kept for API compatibility).
        max_iter: Maximum iterations (unused, kept for API compatibility).

    Returns:
        Matrix (n x h+1) where:
            - Column 0: miss probabilities
            - Columns 1:h: hit probabilities at each level
    """
    from .miss import cache_xi_fp

    gamma = np.asarray(gamma, dtype=np.float64)
    m = np.asarray(m, dtype=np.float64).ravel()

    n = gamma.shape[0]
    h = gamma.shape[1]

    # Get xi using fixed point method (matches MATLAB cache_xi_fp)
    xi, _, _, _ = cache_xi_fp(gamma, m)

    # Build probability matrix (n x h+1)
    # Column 0: miss probability, columns 1:h: hit at each level
    prob = np.zeros((n, h + 1))

    for i in range(n):
        # S_i = gamma(i,:) * xi
        S_i = np.dot(gamma[i, :], xi)

        # Miss probability: 1 / (1 + S_i)
        prob[i, 0] = 1.0 / (1.0 + S_i)

        # per-list share gamma(i,j) xi(j) / (1 + S_i); until 2026-11-14 the
        # aggregate S_i/(1+S_i) was broadcast into every hit column
        prob[i, 1:h + 1] = gamma[i, :] * np.ravel(xi) / (1.0 + S_i)

    return prob


__all__ = [
    'cache_xi_iter',
    'cache_spm',
    'cache_prob_spm',
    'cache_prob_fpi',
]

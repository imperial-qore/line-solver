"""
Quadrature Methods for Normalizing Constant Computation.

Native Python implementations of numerical integration methods for
computing normalizing constants in product-form queueing networks.

Key functions:
    pfqn_mmint2: McKenna-Mitra integral using scipy.integrate
    pfqn_mmint2_gausslegendre: Gauss-Legendre quadrature
    pfqn_mmint2_gausslaguerre: Gauss-Laguerre quadrature
    pfqn_mmsample2: Monte Carlo sampling (McKenna-Mitra grid) for repairman models

References:
    McKenna, J., and Mitra, D. "Integral representations and asymptotic
    expansions for closed Markovian queueing networks: Normal usage."
    Bell System Technical Journal 61.5 (1982): 661-683.
    Original MATLAB: matlab/src/api/pfqn/pfqn_mmint2*.m
"""

import numpy as np
from scipy import integrate
from scipy.special import gammaln
from typing import Tuple, Optional
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.laguerre import laggauss


def factln(n: float) -> float:
    """Compute log(n!) using log-gamma function."""
    if n <= 0:
        return 0.0
    return gammaln(n + 1)


def factln_vec(arr: np.ndarray) -> np.ndarray:
    """Compute log(n!) element-wise for an array."""
    arr = np.asarray(arr, dtype=float)
    result = np.zeros_like(arr)
    mask = arr > 0
    result[mask] = gammaln(arr[mask] + 1)
    return result


def logsumexp(x: np.ndarray) -> float:
    """
    Compute log(sum(exp(x))) in a numerically stable way.

    Args:
        x: Array of values

    Returns:
        log(sum(exp(x)))
    """
    x = np.asarray(x).flatten()
    x_max = np.max(x)
    if not np.isfinite(x_max):
        return float('-inf')
    return x_max + np.log(np.sum(np.exp(x - x_max)))


def pfqn_mmint2(L: np.ndarray, N: np.ndarray, Z: np.ndarray,
                m: int = 1) -> Tuple[float, float]:
    """
    McKenna-Mitra integral form using scipy.integrate.

    Computes the normalizing constant using numerical integration of the
    McKenna-Mitra integral representation.

    Args:
        L: Service demand vector (R,)
        N: Population vector (R,)
        Z: Think time vector (R,)
        m: Replication factor (default: 1)

    Returns:
        Tuple of (G, lG):
            - G: Normalizing constant
            - lG: Logarithm of normalizing constant

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_mmint2.m
    """
    L = np.asarray(L, dtype=float).flatten()
    N = np.asarray(N, dtype=float).flatten()
    Z = np.asarray(Z, dtype=float).flatten()

    # Find non-zero classes
    nnzClasses = np.where(N > 0)[0]

    if len(nnzClasses) == 0:
        return 1.0, 0.0

    order = 12
    Lr = L[nnzClasses]
    Nr = N[nnzClasses]
    Zr = Z[nnzClasses]

    # Integrate over [0, inf). The integrand exp(g(u)), with
    # g(u) = -u + sum_r N_r log(Z_r + L_r u), is log-concave, so it is unimodal
    # and its mass sits around the mode u*, which grows with sum(N). A fixed
    # cutoff (the old 1-1e-12 quantile of the unit exponential, u = 27.6) drops
    # that mass at large populations. The cutoff is placed where g has fallen
    # K below its peak: by concavity the dropped tail is then at most
    # exp(-K)/(1-exp(-K)) of the integral, and K = order*log(10)+log(2) keeps
    # it below 10^-order. The integrand is scaled by exp(-g(u*)).
    def g(u):
        with np.errstate(divide='ignore'):
            return -u + float(np.sum(Nr * np.log(Zr + Lr * u)))

    def dg(u):
        with np.errstate(divide='ignore'):
            return -1.0 + float(np.sum(Nr * Lr / (Zr + Lr * u)))

    if dg(0.0) <= 0:
        ustar = 0.0
    else:
        a, b = 0.0, float(np.sum(Nr))
        for _ in range(200):
            c = 0.5 * (a + b)
            if dg(c) > 0:
                a = c
            else:
                b = c
            if b - a <= 1e-14 * max(1.0, b):
                break
        ustar = 0.5 * (a + b)
    gstar = g(ustar)
    K = order * np.log(10.0) + np.log(2.0)
    width = max(ustar, 1.0)
    while g(ustar + width) > gstar - K:
        width *= 2.0
    a, b = ustar, ustar + width
    for _ in range(200):
        c = 0.5 * (a + b)
        if g(c) > gstar - K:
            a = c
        else:
            b = c
        if b - a <= 1e-12 * max(1.0, b):
            break
    uhi = b

    def f(u):
        return np.exp(g(u) - gstar)

    pts = [ustar] if 0.0 < ustar < uhi else None
    result, _ = integrate.quad(f, 0.0, uhi, epsabs=10.0 ** (-order),
                               epsrel=10.0 ** (-order), limit=500, points=pts)
    lG = gstar + np.log(result) - np.sum(factln_vec(N))

    G = np.exp(lG) if lG > -700 else 0.0

    return G, lG


# The 20000-point Gauss-Legendre rule on [0,1e6] that MATLAB tabulates in
# gausslegendre-data.mat (gausslegendre-nodes.txt / -weights.txt). Only its
# first n nodes are ever read, so they are generated on demand and cached.
_GL_NTOT = 20000
_gl_cache = {'n': 0, 'nodes': None, 'weights': None}


def _gausslegendre_prefix(n: int, ntot: int = _GL_NTOT) -> Tuple[np.ndarray, np.ndarray]:
    """First n nodes and weights (ascending) of the ntot-point Gauss-Legendre
    rule mapped to [0, 1e6], i.e. the prefix of MATLAB's tabulated rule.

    The roots of P_ntot nearest x=-1 are found by Newton iteration on the
    three-term Legendre recurrence from the Tricomi initial guess, and the
    weights are 2/((1-x^2) P_ntot'(x)^2); this reproduces the table to its
    printed precision without computing (or storing) all 20000 nodes."""
    n = int(min(max(n, 0), ntot))
    if n == 0:
        return np.zeros(0), np.zeros(0)
    if _gl_cache['nodes'] is None or _gl_cache['n'] < n:
        k = np.arange(1, n + 1, dtype=float)
        # the k-th root counted from x=-1 sits at cos(theta) with theta near pi
        theta = np.pi * (ntot - k + 1 - 0.25) / (ntot + 0.5)
        x = (1 - (ntot - 1) / (8.0 * ntot ** 3)
             - (39 - 28 / np.sin(theta) ** 2) / (384.0 * ntot ** 4)) * np.cos(theta)

        def _legendre_and_deriv(xv):
            p0 = np.ones_like(xv)
            p1 = xv.copy()
            for j in range(2, ntot + 1):
                p0, p1 = p1, ((2 * j - 1) * xv * p1 - (j - 1) * p0) / j
            dp = ntot * (xv * p1 - p0) / (xv * xv - 1)
            return p1, dp

        for _ in range(30):
            pn, dpn = _legendre_and_deriv(x)
            dx = pn / dpn
            x = x - dx
            if np.max(np.abs(dx)) < 1e-15:
                break
        _, dpn = _legendre_and_deriv(x)
        w = 2.0 / ((1 - x * x) * dpn * dpn)
        _gl_cache['n'] = n
        _gl_cache['nodes'] = (x + 1) * 1e6 / 2
        _gl_cache['weights'] = w * 1e6 / 2
    return _gl_cache['nodes'][:n], _gl_cache['weights'][:n]


def pfqn_mmint2_gausslegendre(L: np.ndarray, N: np.ndarray, Z: np.ndarray,
                               m: int = 1) -> Tuple[float, float]:
    """
    McKenna-Mitra integral with Gauss-Legendre quadrature in [0,1e6].

    As MATLAB pfqn_mmint2_gausslegendre, the integrand is evaluated on the
    first n = max(300, min(20000, 2*(sum(N)+m-1)-1)) nodes of the tabulated
    20000-point Gauss-Legendre rule on [0,1e6].

    Args:
        L: Service demand vector (R,)
        N: Population vector (R,)
        Z: Think time vector (R,)
        m: Replication factor (default: 1)

    Returns:
        Tuple of (G, lG):
            - G: Normalizing constant
            - lG: Logarithm of normalizing constant

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_mmint2_gausslegendre.m
    """
    L = np.asarray(L, dtype=float).flatten()
    N = np.asarray(N, dtype=float).flatten()
    Z = np.asarray(Z, dtype=float).flatten()

    # use at least 300 points
    n = int(max(300, min(_GL_NTOT, 2 * (np.sum(N) + m - 1) - 1)))
    nodes, weights = _gausslegendre_prefix(n)

    with np.errstate(divide='ignore'):
        # y(i) = N*log(Z+L*node_i)'
        y = np.log(Z.reshape(1, -1) + L.reshape(1, -1) * nodes.reshape(-1, 1)) @ N
        # The multiplicity factor u^(m-1) belongs INSIDE the integral, per node.
        # MATLAB adds (m-1)*sum(log(nodes)) as one constant to lG instead, which
        # is only equivalent at m=1 (where both vanish); the per-node form is kept.
        g = np.log(weights) - nodes + y + (m - 1) * np.log(nodes)

    coeff = -np.sum(factln_vec(N)) - factln(m - 1)

    # log(sum(exp(g))) evaluated by the logsumexp trick, MATLAB's fallback
    lG = logsumexp(g) + coeff

    G = np.exp(lG) if np.isfinite(lG) and lG > -700 else 0.0

    return G, lG


def pfqn_mmint2_gausslaguerre(L: np.ndarray, N: np.ndarray, Z: np.ndarray,
                               m: int = 1) -> Tuple[float, float]:
    """
    McKenna-Mitra integral with Gauss-Laguerre quadrature.

    Uses Gauss-Laguerre quadrature which is naturally suited for
    integrals with exponential decay.

    Args:
        L: Service demand vector (R,)
        N: Population vector (R,)
        Z: Think time vector (R,)
        m: Replication factor (default: 1)

    Returns:
        Tuple of (G, lG):
            - G: Normalizing constant
            - lG: Logarithm of normalizing constant

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_mmint2_gausslaguerre.m
    """
    L = np.asarray(L, dtype=float).flatten()
    N = np.asarray(N, dtype=float).flatten()
    Z = np.asarray(Z, dtype=float).flatten()

    # Find non-zero classes
    nonzeroClasses = np.where(N > 0)[0]

    if len(nonzeroClasses) == 0:
        return 1.0, 0.0

    # Number of quadrature points
    n = min(300, 2 * int(np.sum(N)) + 1)
    n = max(n, 50)  # At least 50 points

    # Get Gauss-Laguerre nodes and weights
    # For Laguerre polynomials, the integral is exp(-x) * f(x) from 0 to inf
    x, w = laggauss(n)

    # Compute integrand values
    F = np.zeros(n)
    for i in range(n):
        terms = Z[nonzeroClasses] + L[nonzeroClasses] * x[i]
        terms = np.maximum(terms, 1e-300)
        F[i] = (m - 1) * np.log(max(x[i], 1e-300)) + np.dot(N[nonzeroClasses], np.log(terms))

    # Log of weighted integrand
    # Note: Gauss-Laguerre weights include the exp(-x) factor
    g = np.log(np.maximum(w, 1e-300)) + F - np.sum(factln_vec(N)) - factln(m - 1)

    # Use logsumexp for numerical stability
    lG = logsumexp(g)

    G = np.exp(lG) if np.isfinite(lG) and lG > -700 else 0.0

    return G, lG


def pfqn_mmsample2(L: np.ndarray, N: np.ndarray, Z: np.ndarray,
                   samples: int = 10000) -> Tuple[float, float]:
    """
    Monte Carlo sampling for the normalizing constant of a repairman model
    based on the McKenna-Mitra integral form.

    As MATLAB pfqn_mmsample2: the demands are scaled so that all coefficients
    are >= 1, the integration grid mixes uniform draws on [0,1] with a logspace
    grid on [1,1e5] (sorted), and the integral is a left Riemann sum over the
    resulting panels, evaluated in the log domain.

    Args:
        L: Service demand vector (R,)
        N: Population vector (R,)
        Z: Think time vector (R,)
        samples: Number of samples (grid points)

    Returns:
        Tuple of (G, lG):
            - G: Normalizing constant estimate
            - lG: Logarithm of normalizing constant

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_mmsample2.m
    """
    L = np.asarray(L, dtype=float).flatten()
    N = np.asarray(N, dtype=float).flatten()
    Z = np.asarray(Z, dtype=float).flatten()
    R = len(N)
    # Scale so that all coefficients are >=1.
    scaleFactor = 1e-7 + float(np.min(np.concatenate([L, Z])))
    L = L / scaleFactor
    Z = Z / scaleFactor
    c = 0.5
    # The quadrature nodes must be SORTED: v mixes uniform draws with a logspace
    # grid, so diff(v) on the raw concatenation is sign-indefinite.
    v = np.sort(np.concatenate([np.random.rand(int(np.ceil(c * samples))),
                                np.logspace(0, 5, int(np.ceil(samples * (1 - c))))]))
    du = np.concatenate([[v[0]], np.diff(v)])  # panel widths, first panel covering [0,v(1)]
    # McKenna-Mitra: G = 1/prod(N_r!) * int_0^inf exp(-u) prod_r (Z_r + L_r u)^N_r du.
    with np.errstate(divide='ignore'):
        ZL = np.log(Z.reshape(1, -1) + L[:R].reshape(1, -1) * v.reshape(-1, 1))
        lterms = np.log(du) - v + ZL @ N
    lmax = np.max(lterms)
    lG = lmax + np.log(np.sum(np.exp(lterms - lmax))) - np.sum(factln_vec(N))
    lG = lG + np.sum(N) * np.log(scaleFactor)  # rescale
    G = np.exp(lG) if np.isfinite(lG) and lG > -700 else 0.0
    return float(G), float(lG)


__all__ = [
    'pfqn_mmint2',
    'pfqn_mmint2_gausslegendre',
    'pfqn_mmint2_gausslaguerre',
    'pfqn_mmsample2',
    'logsumexp',
]

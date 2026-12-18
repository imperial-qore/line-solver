"""
PFQN Utility Functions.

Native Python implementations of utility functions for Product-Form
Queueing Network analysis, including load-dependent scaling, multiserver
scaling, and normalizing constant sanitization.

Key functions:
    pfqn_lldfun: Load and queue-dependent scaling function
    pfqn_mu_ms: Multi-server load-dependent service rate
    pfqn_nc_sanitize: Sanitize and preprocess NC parameters
    pfqn_cdfun: Class-dependence function
    multichoose: Combinations with repetition
    matchrow: Find row index in matrix
    oner: Increment vector at position

References:
    Original MATLAB: matlab/src/api/pfqn/pfqn_*.m
"""

import math
import numpy as np
from scipy.special import gammaln
from typing import Tuple, Optional, List
from itertools import combinations_with_replacement
from ...constants import SchedStrategy


def factln(n: float) -> float:
    """
    Compute log(n!) using log-gamma function.

    Args:
        n: Non-negative number

    Returns:
        log(n!) = log(Gamma(n+1))
    """
    if n <= 0:
        return 0.0
    return gammaln(n + 1)


def factln_vec(arr: np.ndarray) -> np.ndarray:
    """
    Compute log(n!) element-wise for an array.

    Args:
        arr: Array of non-negative numbers

    Returns:
        Array of log(n!) values
    """
    arr = np.asarray(arr, dtype=float)
    result = np.zeros_like(arr)
    mask = arr > 0
    result[mask] = gammaln(arr[mask] + 1)
    return result


# exp(-x) underflows to exactly 0 for x > 745.13; beyond that softmin is min.
_SOFTMIN_MAX_EXPONENT = 745.0


def softmin(a: float, b: float, alpha: float = 20.0) -> float:
    """
    Compute a smooth approximation to min(a, b) using weighted average.

    Matches MATLAB formula: (x*exp(-alpha*x) + y*exp(-alpha*y)) / (exp(-alpha*x) + exp(-alpha*y))

    Args:
        a: First value
        b: Second value
        alpha: Smoothing parameter (larger = sharper approximation)

    Returns:
        Smooth approximation of min(a, b)
    """
    if alpha <= 0:
        return min(a, b)

    # see _kb/03-api-layer.md for rationale
    lo, hi = (a, b) if a <= b else (b, a)
    gap = hi - lo
    if not gap < _SOFTMIN_MAX_EXPONENT / alpha:
        return float(lo)
    w = math.exp(-alpha * gap)
    return float(lo + gap * w / (1.0 + w))


def oner(n: np.ndarray, s: int) -> np.ndarray:
    """
    Return a copy of n with position s reduced by 1.

    Args:
        n: Population vector
        s: Index to decrement (0-based)

    Returns:
        Copy of n with n[s] -= 1
    """
    n_copy = np.asarray(n, dtype=float).copy()
    if 0 <= s < len(n_copy):
        n_copy[s] = max(0, n_copy[s] - 1)
    return n_copy


def multichoose(r: int, n: int) -> np.ndarray:
    """
    Generate all combinations with repetition.

    Returns all ways to choose n items from r categories with repetition,
    where the result is a matrix with each row being a combination.

    Args:
        r: Number of categories
        n: Number of items to choose

    Returns:
        Matrix (C x r) where C = C(n+r-1, r-1) is the number of combinations
    """
    if r <= 0 or n < 0:
        return np.array([[]])

    if n == 0:
        return np.zeros((1, r), dtype=int)

    # Generate all combinations with repetition
    # Each combination represents how many of each category
    result = []

    def generate_combinations(remaining: int, categories_left: int, current: List[int]):
        if categories_left == 1:
            result.append(current + [remaining])
            return
        for i in range(remaining + 1):
            generate_combinations(remaining - i, categories_left - 1, current + [i])

    generate_combinations(n, r, [])

    return np.array(result, dtype=int)


def multichoosecon(n: np.ndarray, S: int) -> np.ndarray:
    """
    Pick vectors of S elements from the available units in vector n.

    Twin of MATLAB multichoosecon.m. Unlike multichoose, the count drawn from
    category i is capped by n[i], so the enumeration never proposes a job of a
    class the station does not hold.

    Args:
        n: Per-category availability
        S: Number of units to draw

    Returns:
        Matrix (C x len(n)) of draws, one per row; empty when S exceeds sum(n)
    """
    n = np.asarray(n, dtype=int).ravel()
    R = n.size
    if S < 0 or R == 0:
        return np.zeros((0, R), dtype=int)
    if S == 0:
        return np.zeros((1, R), dtype=int)

    if S == 1:
        rows = []
        for i in range(R):
            if n[i] > 0:
                row = np.zeros(R, dtype=int)
                row[i] = 1
                rows.append(row)
        return np.vstack(rows) if rows else np.zeros((0, R), dtype=int)

    out = []
    for i in range(R):
        if n[i] > 0:
            n_1 = n.copy()
            n_1[i] -= 1
            T = multichoosecon(n_1, S - 1)
            if T.shape[0] == 0:
                continue
            y = np.zeros((T.shape[0], R), dtype=int)
            y[:, i] = 1
            out.append(y + T)
    return np.vstack(out) if out else np.zeros((0, R), dtype=int)


def matchrow(matrix: np.ndarray, row: np.ndarray) -> int:
    """
    Find the index of a row in a matrix.

    Args:
        matrix: 2D array to search in
        row: 1D array to find

    Returns:
        1-based index of the matching row, or 0 if not found
    """
    matrix = np.atleast_2d(np.asarray(matrix))
    row = np.asarray(row).flatten()

    for i in range(matrix.shape[0]):
        if np.array_equal(matrix[i, :len(row)], row):
            return i + 1  # 1-based indexing like MATLAB
    return 0


def pfqn_lldfun(n: np.ndarray, lldscaling: Optional[np.ndarray] = None,
                nservers: Optional[np.ndarray] = None) -> np.ndarray:
    """
    AMVA-QD load and queue-dependent scaling function.

    Computes the scaling factor for load-dependent queueing stations,
    accounting for multi-server stations and general load-dependent
    service rate scaling.

    Args:
        n: Queue population vector (M,)
        lldscaling: Load-dependent scaling matrix (M x Nmax), optional
        nservers: Number of servers per station (M,), optional

    Returns:
        Scaling factor vector (M,)

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_lldfun.m
    """
    if lldscaling is None:
        if nservers is None:
            return np.ones(len(n), dtype=float)
        n_arr = np.asarray(n, dtype=float).ravel()
        ns_arr = np.asarray(nservers, dtype=float).ravel()
        M = n_arr.size
        r = np.ones(M, dtype=float)
        ns_len = ns_arr.size
        alpha = 20.0
        _isinf = math.isinf
        _isnan = math.isnan
        for i in range(M):
            if i < ns_len:
                c = float(ns_arr[i])
                if not _isinf(c):
                    ni = float(n_arr[i])
                    sm = softmin(ni, c, alpha)
                    if _isnan(sm) or sm <= 0.0:
                        sm = ni if ni <= c else c
                        if sm <= 0.0:
                            sm = 1.0
                    r[i] = 1.0 / sm
        return r

    n = np.asarray(n, dtype=float).flatten()
    M = len(n)
    r = np.ones(M)
    alpha = 20.0  # softmin parameter

    if lldscaling is not None:
        lldscaling = np.atleast_2d(np.asarray(lldscaling, dtype=float))
        smax = lldscaling.shape[1]
    else:
        smax = 0

    # Loop invariants, hoisted: the AMVA forward sweep calls this up to four
    # times per sweep, so per-station re-conversion and re-testing showed up.
    nservers_arr = np.asarray(nservers, dtype=float).flatten() if nservers is not None else None
    if lldscaling is not None and smax > 0:
        # A CONSTANT ROW IS A NO-OP ONLY WHEN IT IS ONE. Do not weaken this to
        # np.ptp(row) > 0: that skips alpha(n) = c for every c, so a uniform
        # multiplier runs unscaled and AMVA silently contradicts solver_mvald,
        # pfqn_mvaldmx and SolverCTMC by c. See _kb/03-api-layer.md.
        row_scales = np.any(lldscaling[:, :smax] != 1.0, axis=1)
        x_vals = np.arange(1, smax + 1)
    else:
        row_scales = None

    for i in range(M):
        # Handle servers
        if nservers_arr is not None:
            if i < len(nservers_arr):
                if np.isinf(nservers_arr[i]):
                    # Delay server
                    r[i] = 1.0
                else:
                    # Multi-server station
                    sm = softmin(n[i], nservers_arr[i], alpha)
                    if np.isnan(sm) or sm <= 0:
                        # Fallback if numerical problems in soft-min
                        sm = min(n[i], nservers_arr[i])
                        if sm <= 0:
                            sm = 1.0
                    r[i] = r[i] / sm

        # Handle generic load-dependent scaling
        if row_scales is not None:
            if i < lldscaling.shape[0]:
                if row_scales[i]:
                    scale_val = float(np.interp(n[i], x_vals, lldscaling[i, :smax]))
                    if scale_val > 0 and np.isfinite(scale_val):
                        r[i] = r[i] / scale_val

    return r


def pfqn_mu_ms(N: int, m: int, c: int) -> np.ndarray:
    """
    Compute load-dependent rates for m identical c-server FCFS stations.

    Calculates the effective service rate as a function of the number
    of jobs in the system for a network of m identical stations, each
    with c parallel servers.

    Args:
        N: Maximum population
        m: Number of identical stations
        c: Number of servers per station

    Returns:
        Load-dependent service rate vector (1 x N)

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_mu_ms.m
    """
    if N <= 0:
        return np.array([])

    mu = np.zeros(N)
    g = np.zeros((m, N + 1))  # g[station, population]

    # Auxiliary function to compute g values
    def gnaux(n: int, station: int, c: int, g: np.ndarray) -> float:
        if n == 0:
            return 1.0
        elif station == 0:  # First station (0-indexed)
            # Product of min(1:n, c)
            vals = np.minimum(np.arange(1, n + 1), c)
            return 1.0 / np.prod(vals)
        else:
            result = 0.0
            for k in range(n + 1):
                if k == 0:
                    a = 1.0
                else:
                    vals = np.minimum(np.arange(1, k + 1), c)
                    a = 1.0 / np.prod(vals)

                b = g[station - 1, n - k]
                result += a * b
            return result

    # Fill in the g table
    for n in range(N + 1):
        for station in range(m):
            g[station, n] = gnaux(n, station, c, g)

    # Compute mu from g
    for n in range(1, N + 1):
        if g[m - 1, n] > 0:
            mu[n - 1] = g[m - 1, n - 1] / g[m - 1, n]
        else:
            mu[n - 1] = 0.0

    return mu


def pfqn_nc_sanitize(lam: np.ndarray, L: np.ndarray, N: np.ndarray,
                     Z: np.ndarray, atol: float = 1e-8
                     ) -> Tuple[np.ndarray, np.ndarray, np.ndarray,
                                np.ndarray, float]:
    """
    Sanitize and preprocess network parameters for NC solvers.

    Removes empty/ill-defined classes, rescales demands for numerical
    stability, and reorders classes by think time.

    Args:
        lam: Arrival rate vector
        L: Service demand matrix (M x R)
        N: Population vector
        Z: Think time vector
        atol: Absolute tolerance for numerical comparisons

    Returns:
        Tuple of (lambda, L, N, Z, lGremaind) where:
            - lambda: Sanitized arrival rates
            - L: Sanitized service demands (rescaled)
            - N: Sanitized populations
            - Z: Sanitized think times (rescaled)
            - lGremaind: Log normalization factor from removed classes

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_nc_sanitize.m
    """
    lam = np.asarray(lam, dtype=float).flatten()
    L = np.atleast_2d(np.asarray(L, dtype=float))
    N = np.asarray(N, dtype=float).flatten()
    Z = np.asarray(Z, dtype=float).flatten()

    # Replace NaN with 0
    L = np.nan_to_num(L, nan=0.0)
    Z = np.nan_to_num(Z, nan=0.0)

    # Erase empty classes (N == 0)
    nnzclasses = np.where(N > 0)[0]
    if len(nnzclasses) == 0:
        return lam, L, N, Z, 0.0

    L = L[:, nnzclasses]
    N = N[nnzclasses]
    Z = Z[nnzclasses] if len(Z) > 0 else np.zeros(len(nnzclasses))
    lam = lam[nnzclasses] if len(lam) > 0 else np.zeros(len(nnzclasses))

    # Erase ill-defined classes (sum of L and Z < atol)
    class_totals = np.sum(L, axis=0) + Z
    valid_classes = np.where(class_totals >= atol)[0]
    if len(valid_classes) < L.shape[1]:
        L = L[:, valid_classes]
        N = N[valid_classes]
        Z = Z[valid_classes]
        lam = lam[valid_classes]

    lGremaind = 0.0

    # Find zero demand classes (all stations have demand < atol)
    R = L.shape[1]
    zerodemands = []
    for r in range(R):
        if np.max(L[:, r]) < atol:
            zerodemands.append(r)

    if len(zerodemands) > 0:
        zerodemands = np.array(zerodemands)
        # Contribution from zero-demand classes
        for r in zerodemands:
            if Z[r] > 0:
                lGremaind += N[r] * np.log(Z[r]) - factln(N[r])

        # Remove zero-demand classes
        keep = np.setdiff1d(np.arange(R), zerodemands)
        if len(keep) > 0:
            L = L[:, keep]
            Z = Z[keep]
            N = N[keep]
            lam = lam[keep] if len(lam) > 0 else np.array([])
        else:
            return lam, np.zeros((L.shape[0], 0)), np.array([]), np.array([]), lGremaind

    if L.shape[1] == 0:
        return lam, L, N, Z, lGremaind

    # Rescale demands for numerical stability
    Lmax = np.max(L, axis=0)
    Lmax[Lmax < atol] = 1.0  # Avoid division by zero

    L = L / Lmax
    Z = Z / Lmax
    lGremaind += np.dot(N, np.log(Lmax))

    # Sort from smallest to largest think time
    if len(Z) > 0 and np.sum(Z) > 0:
        rsort = np.argsort(Z)
        L = L[:, rsort]
        Z = Z[rsort]
        N = N[rsort]
        if len(lam) > 0:
            lam = lam[rsort]

    # Ensure zero think time classes are first
    zerothinktimes = np.where(Z < atol)[0]
    nonzerothinktimes = np.setdiff1d(np.arange(L.shape[1]), zerothinktimes)
    order = np.concatenate([zerothinktimes, nonzerothinktimes])

    L = L[:, order]
    N = N[order]
    Z = Z[order]
    if len(lam) > 0:
        lam = lam[order]

    return lam, L, N, Z, lGremaind


def pfqn_cdfun(nvec: np.ndarray, cdscaling: Optional[List] = None,
               class_idx: int = 0) -> np.ndarray:
    """
    AMVA-QD class-dependence function for queue-dependent scaling.

    Returns, for every station i, the reciprocal of the class-dependent scaling

        beta_{i,r}(n_i1, ..., n_iR)

    evaluated at the per-class population vector nvec[i, :], for class
    r = class_idx.

    cdscaling[i] is a callable of the per-class population vector at station i.
    It may return either

    - a scalar, i.e. a chain-independent scaling beta_i(n) shared by every class
      (the common case, and the historical contract), or
    - an array of length R, i.e. the per-class scalings
      [beta_{i,1}(n), ..., beta_{i,R}(n)], of which element class_idx is taken.

    The per-class form expresses Sauer's chain-dependent service rates
    mu_{r,i}(n) (Sauer 1983, "Computational Algorithms for State-Dependent
    Queueing Networks", eq. (40)), so a single class-dependence mechanism covers
    both the chain-independent and the chain-specific cases.

    An empty (None) entry means station i declares no class dependence and is
    left at the neutral scaling 1.

    Args:
        nvec: Population state matrix (M x R) or vector (M,)
        cdscaling: List of class-dependence callables, one per station
        class_idx: 0-based class index selecting beta_{i,r} (default: 0)

    Returns:
        Scaling factor vector (M,)

    References:
        Original MATLAB: matlab/src/api/pfqn/pfqn_cdfun.m
    """
    nvec = np.atleast_2d(np.asarray(nvec, dtype=float))
    M = nvec.shape[0]
    r = np.ones(M)

    if cdscaling is not None and len(cdscaling) > 0:
        for i in range(M):
            if i < len(cdscaling) and cdscaling[i] is not None:
                # A handle that raises is NOT caught here. Swallowing it left the
                # station at the neutral scaling 1, i.e. the load-INDEPENDENT
                # answer, reported as though the declared dependence had been
                # applied: ld_joint_dependence indexed the per-class vector as a
                # matrix and its eta was silently dropped in every native solve.
                val = cdscaling[i](nvec[i, :])
                val_arr = np.atleast_1d(np.asarray(val, dtype=float))
                if val_arr.size > 1:
                    # per-class beta_{i,r}: select the requested class
                    scale_val = float(val_arr[class_idx])
                else:
                    scale_val = float(val_arr[0])
                if scale_val > 0 and np.isfinite(scale_val):
                    r[i] = 1.0 / scale_val

    return r


def pfqn_jdfun(nvec: np.ndarray, jdscaling: Optional[List] = None,
               class_idx: int = 0) -> np.ndarray:
    """
    AMVA joint-dependence function for non-product-form scaling.

    Returns, for every station i, the reciprocal of the joint-dependent scaling

        eta_i(n_i1, ..., n_iR)

    evaluated at the joint per-class population vector nvec[i, :], for class
    r = class_idx.

    jdscaling[i] is a callable of the joint per-class population vector at
    station i. It may return either

    - a scalar, i.e. a scaling eta_i(n) shared by every class (broadcast, as in
      the flagship min(ni[0], c)), or
    - an array of length R, i.e. per-class scalings [eta_{i,1}(n), ...,
      eta_{i,R}(n)], of which element class_idx is taken (Sauer's
      chain-dependent rate mu_{r,i}(n)).

    Unlike pfqn_cdfun (product-form beta_{i,r} depending on the own-class
    marginal n_{i,r}), eta may read the joint vector arbitrarily and is
    therefore NON-product-form: the AMVA result is an approximation with no
    exactness/uniqueness guarantee. The numerical evaluation matches
    pfqn_cdfun; the distinction is semantic and carried by sn.jdscaling.

    An empty (None) entry means station i declares no joint dependence and is
    left at the neutral scaling 1.

    Args:
        nvec: Population state matrix (M x R) or vector (M,)
        jdscaling: List of joint-dependence callables, one per station
        class_idx: 0-based class index selecting eta_{i,r} (default: 0)

    Returns:
        Scaling factor vector (M,)
    """
    return pfqn_cdfun(nvec, jdscaling, class_idx)


def _amva_is_fcfs(sched_val) -> bool:
    """True when a per-station discipline names FCFS, whatever its type.

    The arms are ordered by how specific the type is, and a NUMPY integer has to
    be one of them. `np.full(M, SchedStrategy.FCFS)` on the canonical IntEnum
    yields an int64 array, whose elements are neither `int` nor `str` and carry
    no `.name`, so a three-arm test that stops at those three answered False for
    every station and silently served an FCFS queue as PS. It was invisible
    while `linearizer.py` kept a STRING-valued copy of the enum, because that
    one made the same call produce an object array of members.
    """
    if isinstance(sched_val, str):          # np.str_ subclasses str, so this is first
        return sched_val.upper() == 'FCFS'
    if isinstance(sched_val, (int, np.integer)):   # an IntEnum member lands here too
        return int(sched_val) == int(SchedStrategy.FCFS)
    return getattr(sched_val, 'name', None) == 'FCFS'


def _amva_prep(L, N, Z):
    """Normalize (L, N, Z) to float arrays of shape (M,R), (R,), (R,)."""
    L = np.asarray(L, dtype=np.float64)
    N = np.asarray(N, dtype=np.float64).flatten()
    R = len(N)
    if L.ndim == 1:
        L = L.reshape(-1, 1) if R == 1 else L.reshape(1, -1)
    if Z is None:
        Z = np.zeros(R)
    else:
        Z = np.asarray(Z, dtype=np.float64)
        if Z.ndim > 1:
            Z = Z.sum(axis=0)
        Z = Z.flatten()
    return L, N, Z, L.shape[0], R


__all__ = [
    'factln',
    'factln_vec',
    'softmin',
    'oner',
    'multichoose',
    'matchrow',
    'pfqn_lldfun',
    'pfqn_mu_ms',
    'pfqn_nc_sanitize',
    'pfqn_cdfun',
]

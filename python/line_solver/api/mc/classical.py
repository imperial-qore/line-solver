"""
Classical iterative solvers for the stationary distribution of a CTMC.

Power method on the uniformised DTMC, point Jacobi, forward Gauss-Seidel and
successive over-relaxation (SOR) for p*Q = 0, sum(p) = 1 (Stewart 1994, ch. 3;
Haverkort 1998, sec. 15.1.3). Native twins of MATLAB ctmc_power.m,
ctmc_jacobi.m, ctmc_gaussseidel.m and ctmc_sor.m, sharing one loop as the
MATLAB private stationary_sweep_iterate.m does.

For k = 0..maxiter the loop forms r = x*Q and stops with flag 0 when
relres = |r|_1/max|q_ii| <= tol, with flag 1 at k == maxiter, and otherwise
applies one sweep and renormalises x to sum 1; iter is the number of sweeps
that produced the returned vector. Flag 2: a zero diagonal entry (Jacobi,
Gauss-Seidel, SOR only); flag 4: a sweep summed to zero or a non-finite value.

Periodic chains: the power method uses q = 1.1*max|q_ii| (the uniformisation
rate of ctmc_uniformization), so every state keeps a self-loop and the
uniformised matrix is aperiodic; it converges on any irreducible generator.
Jacobi's iteration matrix is similar to the embedded jump chain, so it
oscillates (flag 1) when that chain is periodic, e.g. on birth-death chains.
Gauss-Seidel and SOR do not have that failure.

Reducible chains: with one closed class the iteration converges to the unique
stationary vector, with several to the one reached from p0, the same
non-uniqueness ctmc_gmres and ctmc_bicgstab meet as a singular system.

Key algorithms:
    ctmc_power: power method on P = I + Q/q
    ctmc_jacobi: point Jacobi on Q'x = 0
    ctmc_gaussseidel: forward Gauss-Seidel on Q'x = 0
    ctmc_sor: SOR with fixed or adaptive (Carre/Young) relaxation factor
"""

from typing import Optional, Tuple

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve_triangular

CLASSICAL_DEFAULT_TOL = 1e-12
CLASSICAL_DEFAULT_MAXITER = 10000

_ADAPT_EVERY = 10
_OMEGA_CAP = 1.95
_DIVERGE_FACTOR = 100.0


def _sweep_iterate(kind: str, Q, tol: Optional[float], maxiter: Optional[int],
                   omega: Optional[float], p0):
    tol = CLASSICAL_DEFAULT_TOL if tol is None else float(tol)
    maxiter = CLASSICAL_DEFAULT_MAXITER if maxiter is None else int(maxiter)
    Qc = sp.csc_matrix(Q, dtype=np.float64)
    Qc.sum_duplicates()
    Qc.sort_indices()
    n = Qc.shape[0]
    if Qc.shape[1] != n:
        raise ValueError("Q must be a square infinitesimal generator")
    if p0 is None:
        x = np.full(n, 1.0 / n)
    else:
        x = np.asarray(p0, dtype=np.float64).ravel().copy()
        x = x / x.sum()
    adaptive = kind == 'sor' and (omega is None or not omega > 0)
    if kind == 'sor':
        if adaptive:
            omega = 1.0
        elif not (0 < omega < 2):
            raise ValueError("SOR relaxation factor omega must lie in (0,2), got %g" % omega)
    elif kind == 'gaussseidel':
        omega = 1.0
    else:
        omega = None

    d = np.asarray(Qc.diagonal(), dtype=np.float64)
    qmax = float(np.max(np.abs(d))) if n > 0 else 0.0
    if qmax == 0:
        return x, 0, 0.0, 0, omega
    QcT = Qc.T.tocsr()  # row j of Q' holds column j of Q: r = Q' x
    if kind != 'power' and np.any(d == 0):
        return x, 2, float(np.abs(QcT @ x).sum()) / qmax, 0, omega

    q = 1.1 * qmax
    if kind == 'jacobi':
        R = (Qc - sp.diags(d)).T.tocsr()
    elif kind in ('gaussseidel', 'sor'):
        A = Qc.T.tocsr()
        Dm = sp.diags(d)
        Lo = sp.tril(A, k=-1)
        Up = sp.triu(A, k=1).tocsr()
        M = None
        M_omega = None
    frozen = False
    d_prev = np.nan
    d_cur = np.nan
    relres_ref = None
    it = 0
    relres = np.inf
    for k in range(maxiter + 1):
        r = QcT @ x
        relres = float(np.abs(r).sum()) / qmax
        if relres_ref is None:
            relres_ref = relres
        if relres <= tol:
            return x, 0, relres, it, omega
        if k == maxiter:
            break
        if adaptive and not frozen and relres > _DIVERGE_FACTOR * relres_ref:
            omega = 1.0
            frozen = True
        if kind == 'power':
            xn = x + r / q
        elif kind == 'jacobi':
            xn = -(R @ x) / d
        else:
            if M is None or M_omega != omega:
                M = (Dm + omega * Lo).tocsr()
                M_omega = omega
            xn = spsolve_triangular(M, (1 - omega) * (d * x) - omega * (Up @ x),
                                    lower=True)
        s = xn.sum()
        if not np.all(np.isfinite(xn)) or not np.isfinite(s) or s == 0:
            return x, 4, relres, it, omega
        xn = xn / s
        d_prev = d_cur
        d_cur = float(np.abs(xn - x).sum())
        x = xn
        it = k + 1
        if adaptive and not frozen and it % _ADAPT_EVERY == 0 and d_prev > 0:
            lam = d_cur / d_prev
            if 0 < lam < 1:
                mu2 = (lam + omega - 1) ** 2 / (lam * omega ** 2)
                if 0 <= mu2 < 1:
                    omega_new = min(2.0 / (1.0 + np.sqrt(1.0 - mu2)), _OMEGA_CAP)
                    if omega_new > omega:
                        omega = float(omega_new)
                        relres_ref = float(np.abs(QcT @ x).sum()) / qmax
    return x, 1, relres, it, omega


def ctmc_power(Q, tol: Optional[float] = None, maxiter: Optional[int] = None,
               p0=None) -> Tuple[np.ndarray, int, float, int]:
    """
    Stationary distribution by the power method on P = I + Q/q, q = 1.1*max|q_ii|.

    Args:
        Q: infinitesimal generator (dense or sparse)
        tol: scaled residual tolerance |p*Q|_1/max|q_ii| (default 1e-12)
        maxiter: sweep cap (default 10000)
        p0: initial vector (default uniform)

    Returns:
        (p, flag, relres, iter) with p a 1D array summing to 1.
    """
    x, flag, relres, it, _ = _sweep_iterate('power', Q, tol, maxiter, None, p0)
    return x, flag, relres, it


def ctmc_jacobi(Q, tol: Optional[float] = None, maxiter: Optional[int] = None,
                p0=None) -> Tuple[np.ndarray, int, float, int]:
    """
    Stationary distribution by the point Jacobi iteration x <- -D^{-1}(L+U)x on Q'x = 0.

    Stops with flag 1 when the embedded jump chain is periodic (see module docstring).

    Returns:
        (p, flag, relres, iter)
    """
    x, flag, relres, it, _ = _sweep_iterate('jacobi', Q, tol, maxiter, None, p0)
    return x, flag, relres, it


def ctmc_gaussseidel(Q, tol: Optional[float] = None, maxiter: Optional[int] = None,
                     p0=None) -> Tuple[np.ndarray, int, float, int]:
    """
    Stationary distribution by forward Gauss-Seidel x <- -(D+L)^{-1}Ux on Q'x = 0.

    Returns:
        (p, flag, relres, iter)
    """
    x, flag, relres, it, _ = _sweep_iterate('gaussseidel', Q, tol, maxiter, 1.0, p0)
    return x, flag, relres, it


def ctmc_sor(Q, tol: Optional[float] = None, maxiter: Optional[int] = None,
             omega: Optional[float] = None,
             p0=None) -> Tuple[np.ndarray, int, float, int, float]:
    """
    Stationary distribution by SOR x <- (D+wL)^{-1}((1-w)D - wU)x on Q'x = 0.

    omega is a fixed relaxation factor in (0,2), or None / <= 0 (default) for the
    adaptive choice: start at 1, every 10 sweeps estimate the SOR radius lambda
    from the ratio of successive iterate differences, recover the Jacobi radius
    mu^2 = (lambda+w-1)^2/(lambda w^2) (Young) and raise w to 2/(1+sqrt(1-mu^2))
    (Carre 1961), capped at 1.95; a hundredfold residual growth after a change
    resets w to 1 for good.

    Returns:
        (p, flag, relres, iter, omega) with omega the factor in use at the stop.
    """
    return _sweep_iterate('sor', Q, tol, maxiter, omega, p0)

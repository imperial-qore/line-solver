"""Exact solver for the strictly convex quadratic programs of the M3A fitters.

The Python counterpart of ``matlab/lib/m3a/lib/thirdparty/QP/QP.m`` (and of the
JAR's ``jline.api.mam.M3a_qp``):

    min  0.5 x' H x + h' x
    s.t. A x <= b,  Aeq x = beq,  lb <= x <= ub

MATLAB solves these with the Goldfarb-Idnani dual active-set method, which
terminates at the exact optimum, and so does this module: start from the
unconstrained minimizer, add the equalities, then repeatedly add the most
violated inequality, dropping any active inequality whose multiplier would turn
negative. Each step recomputes the primal and dual directions from the KKT
system of the current active set, which is affordable because the M3A programs
have at most a few dozen variables. The program is strictly convex, so its
optimum is unique and the answer agrees with MATLAB's to rounding; an iterative
solver (SLSQP, OSQP) stops at its own tolerance instead, which is what made the
fitters disagree with MATLAB in the fourth digit.

Linearly dependent equality rows are allowed as long as they are consistent
(the M3A marking programs pass two proportional rows), mirroring the 'Rank
deficient Feasible Equality Constraints' outcome of MATLAB's ReduceQP.
"""
from typing import Optional, Union

import numpy as np

_DEP_TOL = 1e-12
_FEAS_TOL = 1e-12


class QPFailure(RuntimeError):
    """Raised when the quadratic program is infeasible, as MATLAB's QP returns []."""


def _bound_vector(v, n: int, default: float) -> np.ndarray:
    if v is None:
        return np.full(n, default)
    v = np.asarray(v, dtype=float).ravel()
    if v.size == 1:
        return np.full(n, float(v[0]))
    return v


def solve_qp(H: np.ndarray, h: np.ndarray,
             A: Optional[np.ndarray] = None, b: Optional[np.ndarray] = None,
             Aeq: Optional[np.ndarray] = None, beq: Optional[np.ndarray] = None,
             lb: Union[float, np.ndarray, None] = None,
             ub: Union[float, np.ndarray, None] = None) -> np.ndarray:
    """Solve the program; lb/ub are scalars or vectors, +-inf for no bound.

    Raises QPFailure when the program is infeasible.
    """
    H = np.atleast_2d(np.asarray(H, dtype=float))
    f = np.asarray(h, dtype=float).ravel()
    n = f.size
    lbv = _bound_vector(lb, n, -np.inf)
    ubv = _bound_vector(ub, n, np.inf)

    # constraints as n'x >= r (inequality) or n'x = r (equality)
    normals, rhs, is_eq = [], [], []
    if Aeq is not None and np.size(Aeq) > 0:
        Ae = np.atleast_2d(np.asarray(Aeq, dtype=float))
        be = np.asarray(beq, dtype=float).ravel()
        for i in range(Ae.shape[0]):
            normals.append(Ae[i].copy())
            rhs.append(be[i])
            is_eq.append(True)
    if A is not None and np.size(A) > 0:
        Ai = np.atleast_2d(np.asarray(A, dtype=float))
        bi = np.asarray(b, dtype=float).ravel()
        for i in range(Ai.shape[0]):
            normals.append(-Ai[i])
            rhs.append(-bi[i])
            is_eq.append(False)
    # bounds are appended as QP.m does: upper bounds first, then lower bounds
    for j in range(n):
        if np.isfinite(ubv[j]):
            a = np.zeros(n)
            a[j] = -1.0
            normals.append(a)
            rhs.append(-ubv[j])
            is_eq.append(False)
    for j in range(n):
        if np.isfinite(lbv[j]):
            a = np.zeros(n)
            a[j] = 1.0
            normals.append(a)
            rhs.append(lbv[j])
            is_eq.append(False)
    m = len(normals)

    Hinv = np.linalg.inv(H)
    x = -Hinv @ f
    active = []
    u = []

    def directions(np_):
        hn = Hinv @ np_
        if not active:
            return hn, np.zeros(0)
        N = np.column_stack([normals[a] for a in active])
        HN = Hinv @ N
        r = np.linalg.solve(N.T @ HN, N.T @ hn)
        return hn - HN @ r, r

    # equalities first, by full steps (they are never dropped)
    for i in range(m):
        if not is_eq[i]:
            continue
        np_ = normals[i]
        s = np_ @ x - rhs[i]
        z, r = directions(np_)
        ztn = z @ np_
        if ztn <= _DEP_TOL * (np_ @ (Hinv @ np_)):
            # dependent on the rows already active: consistent or infeasible
            if abs(s) > 1e-9 * max(1.0, abs(rhs[i])):
                raise QPFailure('Quadratic programming solver failed: infeasible equality constraints')
            continue
        t = -s / ztn
        x = x + t * z
        u = [u[a] - t * r[a] for a in range(len(active))]
        active.append(i)
        u.append(t)

    max_iter = 10 * (n + m) + 100
    for _ in range(max_iter):
        # most violated inactive inequality
        p = -1
        worst = 0.0
        nx = np.linalg.norm(x)
        for i in range(m):
            if is_eq[i] or i in active:
                continue
            s = normals[i] @ x - rhs[i]
            scale = max(1.0, abs(rhs[i]), np.linalg.norm(normals[i]) * nx)
            if s < -_FEAS_TOL * scale and s < worst:
                worst = s
                p = i
        if p < 0:
            return x
        np_ = normals[p]
        up = 0.0
        added = False
        for _inner in range(max_iter):
            s = np_ @ x - rhs[p]
            z, r = directions(np_)
            ztn = z @ np_
            dependent = ztn <= _DEP_TOL * (np_ @ (Hinv @ np_))
            # partial step: largest step keeping the active inequality multipliers >= 0
            t1 = np.inf
            drop = -1
            for a in range(len(active)):
                if is_eq[active[a]]:
                    continue
                if r[a] > 0:
                    ratio = u[a] / r[a]
                    if ratio < t1:
                        t1 = ratio
                        drop = a
            t2 = np.inf if dependent else -s / ztn
            t = min(t1, t2)
            if np.isinf(t):
                raise QPFailure('Quadratic programming solver failed: infeasible inequality constraints')
            if dependent:
                # dual step only
                u = [u[a] - t * r[a] for a in range(len(active))]
                up += t
                del active[drop]
                del u[drop]
                continue
            x = x + t * z
            u = [u[a] - t * r[a] for a in range(len(active))]
            up += t
            if t2 <= t1:
                active.append(p)
                u.append(up)
                added = True
                break
            del active[drop]
            del u[drop]
        if not added:
            raise QPFailure('Quadratic programming solver failed: maximum iterations reached')
    raise QPFailure('Quadratic programming solver failed: maximum iterations reached')

"""
Continuous-Time Markov Chain (CTMC) analysis algorithms.

Native Python implementations for CTMC steady-state, transient analysis,
and related methods. Uses scipy for linear algebra and numerical integration.

Key algorithms:
    ctmc_solve: Steady-state distribution
    ctmc_makeinfgen: Construct valid infinitesimal generator
    ctmc_transient: Transient probabilities via matrix exponential
    ctmc_uniformization: Transient distribution by Jensen uniformization
    ctmc_randomization: Randomized (uniformized) DTMC P = I + Q/q
    ctmc_stochcomp: Stochastic complementation
"""

import numpy as np
import warnings
from numpy.linalg import LinAlgError
from scipy import linalg
from scipy.linalg import LinAlgWarning
import scipy.sparse as sp
from scipy.sparse import csc_matrix, csr_matrix, issparse, diags
from scipy.sparse.linalg import spsolve, gmres, splu, lsqr
from scipy.sparse.csgraph import connected_components

from ...constants import GlobalConstants
from typing import Dict, Any, Optional, List, Tuple, Union
from dataclasses import dataclass
import json
import os
import tempfile
import time
import platform
from line_solver.api.io.errors import LineNumericalError


# see _kb/03-api-layer.md for rationale
GMRES_MIN_STATES = 6000

# Largest generator this module is willing to densify. A sparse generator at or
# below this order is converted once and solved by the dense LAPACK path, whose
# answer is then bit-identical to a dense caller's; above it every step -- the
# isolated-state elimination, the component split and the factorization --
# stays scipy-sparse, as MATLAB's sparse backslash does. The point is that the
# dense footprint of a CTMC solve is a CONSTANT, not a term that grows with the
# state count, which is what lets the CTMC memory gate price native python by
# the same calibrated sparse-LU law the other three codebases use. See
# api/solvers/ctmc/memory_guard.py.
DENSE_SOLVE_MAX_STATES = GMRES_MIN_STATES

# Column mass below which a state counts as ISOLATED and is eliminated in
# ctmc_solve. The mass is a computed sum, so testing it against an exact zero
# makes the branch depend on the order the terms were accumulated -- i.e. on the
# BLAS kernel, i.e. on the host. Same value the MATLAB and JAR twins use; the
# C++ twin scans stored entries instead, which is exact and needs no tolerance.
# It is RELATIVE to the largest column mass, so scaling every rate by one factor
# (a change of time unit) never changes which states are dropped: an absolute
# 1e-12 eliminated every state of a chain whose rates are all ~1e-14.
ISOLATED_TOL = 1e-12


def _raise_no_recurrent_state():
    """Raised when the active-set elimination in ctmc_solve leaves no state.

    The elimination drops every state with neither inflow nor outflow, i.e. an
    ISOLATED one. Reaching here means no state connected to any other, and an
    all-zero generator is answered uniformly before the loop, so the states did
    carry mass that went nowhere. Returning a uniform vector would NOT satisfy
    p*Q=0 (it is only a shape of the right size) and a caller cannot tell it
    apart from a real answer: a generator missing all its arrivals reads back as
    a plausible mean of cutoff/2. Fail instead. A chain with SEVERAL recurrent
    classes has no unique stationary distribution without an initial vector
    either, and belongs in ctmc_solve_reducible.
    """
    raise ValueError(
        "The infinitesimal generator has no connected state: every state was "
        "eliminated as isolated. This generator admits no unique stationary "
        "distribution. It usually means the generator is malformed -- e.g. "
        "states that carry a diagonal but no transition between them, as "
        "happens when a class of transitions was dropped while building it. "
        "Use ctmc_solve_reducible for a chain with several recurrent classes.")


def issym(Q):
    """Check if matrix contains sympy symbolic expressions."""
    if isinstance(Q, np.ndarray) and Q.dtype != object:
        return False
    if issparse(Q) and Q.dtype != object:
        return False
    import sys
    sympy = sys.modules.get('sympy')
    if sympy is None:
        return False
    if isinstance(Q, sympy.MatrixBase):
        return True
    if isinstance(Q, np.ndarray) and Q.dtype == object:
        return any(isinstance(x, sympy.Basic) for x in Q.flat)
    return False


def ctmc_makeinfgen(Q):
    """
    Convert a matrix into a valid infinitesimal generator for a CTMC.

    An infinitesimal generator has:
    - Row sums equal to zero
    - Non-positive diagonal elements
    - Non-negative off-diagonal elements

    Args:
        Q: Candidate infinitesimal generator matrix

    Returns:
        Valid infinitesimal generator matrix with corrected diagonal
    """
    if issym(Q):
        import sympy
        if isinstance(Q, sympy.MatrixBase):
            M = Q.copy()
        else:
            M = sympy.Matrix(Q.tolist())
        n = M.rows
        for i in range(n):
            M[i, i] = 0
        for i in range(n):
            M[i, i] = -sum(M[i, j] for j in range(n))
        return M

    if issparse(Q):
        # A sparse generator stays sparse. The native CTMC builder assembles Q
        # and every filtration in triplet form, exactly as solver_ctmc.m builds
        # them from `speye`/`0*Q`, and densifying here would put the quadratic
        # peak back that the memory gate then has to price.
        R = Q.tocsr().astype(np.float64)
        R = R - diags(R.diagonal())
        R.eliminate_zeros()
        return (R - diags(np.asarray(R.sum(axis=1)).ravel())).tocsr()

    Q = np.asarray(Q, dtype=np.float64)
    n = Q.shape[0]

    # Extract off-diagonal elements
    result = Q.copy()
    np.fill_diagonal(result, 0.0)

    # Set diagonal to negative row sum (ensures row sums = 0)
    row_sums = result.sum(axis=1)
    np.fill_diagonal(result, -row_sums)

    return result


def _find_weakly_connected_components(Q: np.ndarray) -> List[List[int]]:
    """
    Find weakly connected components in the CTMC graph.

    Args:
        Q: Generator matrix

    Returns:
        List of lists, each containing state indices for a component
    """
    n = Q.shape[0]

    # Build adjacency matrix: B = |Q + Q'| > 0
    B = (abs(Q + Q.T) > 0) if issparse(Q) else (np.abs(Q + Q.T) > 0)

    # Find connected components
    n_components, labels = connected_components(
        csc_matrix(B), directed=False, return_labels=True
    )

    if n_components == 1:
        return [list(range(n))]

    # Group states by component
    components = [[] for _ in range(n_components)]
    for i, label in enumerate(labels):
        components[label].append(i)

    return components


def ctmc_solve(Q: np.ndarray, method: Optional[str] = None) -> np.ndarray:
    """
    Solve for steady-state probabilities of a CTMC.

    Computes the stationary distribution π by solving πQ = 0
    with normalization constraint Σπ = 1.

    Handles reducible CTMCs by decomposing into strongly connected
    components and solving each separately.

    Args:
        Q: Infinitesimal generator matrix (row sums should be zero)
        method: 'gmres', 'bicgstab' or 'direct' to force a solution method,
            or one of the classical iterations 'power', 'jacobi', 'gaussseidel',
            'sor' (used when they converge, the default path otherwise), or
            'gth' for GTH elimination (dense, high relative accuracy); None or
            'default' selects by size, GMRES above GMRES_MIN_STATES states

    Returns:
        Steady-state probability distribution (1D array)
    """
    if issym(Q):
        import sympy
        if isinstance(Q, sympy.MatrixBase):
            Qs = Q.copy()
        else:
            Qs = sympy.Matrix(Q.tolist())
        n = Qs.rows
        if n == 1:
            return sympy.Matrix([[1]])
        Qs = ctmc_makeinfgen(Qs)

        # see _kb/03-api-layer.md for rationale
        from ..sym import prefers_sage, resolve as _resolve_sym
        if prefers_sage():
            engine = _resolve_sym()
            if engine is not None:
                local = dict((str(s), s) for s in Qs.free_symbols)
                symbols = sorted(local)
                r = engine.solve_ctmc(
                    [[str(Qs[i, j]) for j in range(n)] for i in range(n)], symbols)
                # see _kb/03-api-layer.md for rationale
                return sympy.Matrix([[sympy.sympify(p.replace("^", "**"), locals=local)
                                      for p in r["pi"]]])

        def _sym_to_numeric(M):
            # Structure of the generator with all symbols replaced by 1.0
            # (MATLAB: double(subs(Q, symvar(Q), ones(...))))
            return np.array(
                M.subs({s: 1.0 for s in M.free_symbols}).evalf().tolist(),
                dtype=np.float64,
            )

        # Reducible generator: solve each weakly connected component
        # recursively and renormalize (MATLAB ctmc_solve lines 66-82)
        components = _find_weakly_connected_components(_sym_to_numeric(Qs))
        if len(components) > 1:
            pi = sympy.zeros(1, n)
            for comp in components:
                Qc = ctmc_makeinfgen(Qs[comp, comp])
                pc = ctmc_solve(Qc)
                for k, s in enumerate(comp):
                    pi[s] = pc[k]
            return pi / sum(pi)

        # Iteratively trim ISOLATED states, on the COLUMN mass alone. See the
        # numeric branch below for why the row mass must not join the test;
        # ctmc_solve.m tests `colmass ~= 0` on the symbolic side and this is the
        # same test, the substitution of 1.0 for every symbol being what makes
        # a structural zero the only zero left.
        nnzel = np.arange(n)
        Qnnz = Qs
        prev_size = -1
        while Qnnz.rows != prev_size:
            prev_size = Qnnz.rows
            Qabs = np.abs(_sym_to_numeric(Qnnz))
            active = np.where(Qabs.sum(axis=0) > 0)[0]
            if len(active) == 0:
                _raise_no_recurrent_state()
            if len(active) < Qnnz.rows:
                nnzel = nnzel[active]
                Qnnz = ctmc_makeinfgen(Qnnz[list(active), list(active)])

        # Solve pi * Qmod = e_m where Qmod is Qnnz with its last column
        # replaced by ones (normalization), as in the numeric branch
        m = Qnnz.rows
        A = Qnnz.copy()
        for i in range(m):
            A[i, m - 1] = 1
        b = sympy.zeros(m, 1)
        b[m - 1] = 1
        try:
            x = A.T.solve(b)
        except ValueError:  # sympy NonInvertibleMatrixError subclasses ValueError
            # Singular system: re-check reducibility of the trimmed generator
            components = _find_weakly_connected_components(_sym_to_numeric(Qnnz))
            if len(components) > 1:
                pi = sympy.zeros(1, n)
                for comp in components:
                    Qc = ctmc_makeinfgen(Qnnz[comp, comp])
                    pc = ctmc_solve(Qc)
                    for k, s in enumerate(comp):
                        pi[nnzel[s]] = pc[k]
                return pi / sum(pi)
            # NaN signals failure to the caller, as in the numeric branch
            return sympy.nan * sympy.ones(1, n)
        pi = sympy.zeros(1, n)
        for k, s in enumerate(nnzel):
            pi[s] = x[k]
        return pi

    # A sparse generator at or below DENSE_SOLVE_MAX_STATES is densified once
    # and takes the ordinary dense path, so its answer is bit-identical to a
    # dense caller's; a larger one stays sparse to the end. See the constant.
    is_sparse = issparse(Q)
    if is_sparse and Q.shape[0] <= DENSE_SOLVE_MAX_STATES:
        Q = np.asarray(Q.todense(), dtype=np.float64)
        is_sparse = False
    elif is_sparse:
        Q = Q.tocsr().astype(np.float64)
    else:
        Q = np.asarray(Q, dtype=np.float64)
    n = Q.shape[0]

    # Trivial case
    if n == 1:
        return np.array([1.0])

    # Ensure valid generator
    Q = ctmc_makeinfgen(Q)

    # No transitions at all: every distribution satisfies p*Q=0, so the
    # stationary distribution is not unique and uniform is as good as any.
    if (Q.nnz == 0) if is_sparse else np.all(Q == 0):
        return np.ones(n) / n

    # DECOMPOSE BEFORE ELIMINATING, as ctmc_solve.m, Ctmc_solve.java and
    # ctmc_solve.h all do. These are not independent steps in either order: a
    # state isolated in the WHOLE generator is a weakly connected component of
    # its own and carries stationary mass of its own, so eliminating first
    # throws that mass away and renormalizes the rest over it. On the 9-state
    # chain the fork-join H-T transform hands dtmc_solve, MATLAB and the C++
    # twin return [0 .0625 0 .0625 .0625 .25 .25 .25 .0625] while this file
    # returned [0 .25 0 .25 .25 0 0 0 .25]: three of the states zeroed hold a
    # quarter of the mass each. See _kb/03-api-layer.md.
    components = _find_weakly_connected_components(Q)
    if len(components) > 1:
        p = np.zeros(n)
        for comp in components:
            idx = np.array(comp)
            p[idx] = ctmc_solve(ctmc_makeinfgen(Q[np.ix_(idx, idx)]), method)
        return p / p.sum()

    # ELIMINATE ON THE COLUMN MASS ALONE. sum(abs(Q(:,j))) counts the inflow of
    # j plus its own outflow through the diagonal, so it vanishes exactly for an
    # ISOLATED state -- one with neither -- which carries no stationary mass and
    # only makes the system singular. Requiring a nonzero ROW mass as well
    # vanishes exactly for an ABSORBING state, the one state the mass ends up
    # in: dropping it leaves its feeders with nothing to flow into,
    # ctmc_makeinfgen re-zeroes their diagonals, and the elimination cascades
    # until nothing is left and a chain whose distribution is perfectly unique
    # is refused (Q = [[0, 0], [1, -1]] has pi = [1, 0]).
    nnzel = np.arange(n)
    Qnnz = Q.copy()
    Qnnz_prev_size = -1

    while Qnnz.shape[0] != Qnnz_prev_size:
        Qnnz_prev_size = Qnnz.shape[0]
        colmass = (np.asarray(abs(Qnnz).sum(axis=0)).ravel() if is_sparse
                   else np.abs(Qnnz).sum(axis=0))
        active = colmass > ISOLATED_TOL * colmass.max()

        if not np.any(active):
            _raise_no_recurrent_state()

        active_local = np.where(active)[0]
        nnzel = nnzel[active_local]
        Qnnz = Qnnz[np.ix_(active_local, active_local)]
        Qnnz = ctmc_makeinfgen(Qnnz)

    if Qnnz.shape[0] == 0:
        _raise_no_recurrent_state()

    active_idx = nnzel

    # see _kb/03-api-layer.md for rationale
    n_active = len(active_idx)

    # Check for multiple weakly connected components first (matches JAR lines 46-73)
    sub_components = _find_weakly_connected_components(Qnnz)
    if len(sub_components) > 1:
        pi_active = np.zeros(n_active)
        for comp in sub_components:
            idx = np.array(comp)
            Qc = Qnnz[np.ix_(idx, idx)]
            Qc = ctmc_makeinfgen(Qc)
            pc = ctmc_solve(Qc, method)
            for i, state in enumerate(comp):
                pi_active[state] = pc[i]
        if pi_active.sum() > 0:
            pi_active /= pi_active.sum()
        else:
            pi_active = np.ones(n_active) / n_active

        p = np.zeros(n)
        p[active_idx] = pi_active
        if p.sum() > 0:
            p /= p.sum()
        else:
            p = np.ones(n) / n
        return p

    # Classical stationary iterations (Stewart 1994; Haverkort 1998, sec.
    # 15.1.3) on the trimmed generator, before its last column becomes the
    # normalisation column. Their result is used only on convergence; otherwise
    # the default path below (Krylov above GMRES_MIN_STATES, else direct) takes
    # over, as for a Krylov method that fails.
    method = (method or 'default').lower()
    # GTH elimination (Grassmann, Taksar, Heyman 1985): subtraction-free, so it
    # keeps small relative error on stiff chains; falls back to the default path
    # when the trimmed chain has several closed classes.
    if method == 'gth':
        from .gth import ctmc_gth as _ctmc_gth
        xg, gflag = _ctmc_gth(Qnnz)
        if gflag == 0:
            p = np.zeros(n)
            p[active_idx] = xg
            return p
        method = 'default'
    if method in ('power', 'jacobi', 'gaussseidel', 'sor'):
        from . import classical as _classical
        kernel = {'power': _classical.ctmc_power, 'jacobi': _classical.ctmc_jacobi,
                  'gaussseidel': _classical.ctmc_gaussseidel,
                  'sor': _classical.ctmc_sor}[method]
        res = kernel(Qnnz)
        if res[1] == 0:
            p = np.zeros(n)
            p[active_idx] = res[0]
            total = p.sum()
            return p / total if total > 0 else np.ones(n) / n
        method = 'default'

    # Single component: solve Q'x = b with last column replaced by 1s
    # This matches JAR ctmc_solve lines 147-157
    if is_sparse:
        # hstack rather than an element assignment: writing a column into a CSR
        # matrix rebuilds its index arrays once per entry.
        Qsol = sp.hstack([Qnnz[:, :n_active - 1], np.ones((n_active, 1))],
                         format='csr')
    else:
        Qsol = Qnnz.copy()
        Qsol[:, -1] = 1.0  # Replace last column with 1s
    b = np.zeros(n_active)
    b[-1] = 1.0  # Normalization constraint

    pi_active = np.full(n_active, np.nan)
    QsolT = Qsol.T

    # see _kb/03-api-layer.md for rationale
    method = (method or 'default').lower()
    if method in ('gmres', 'bicgstab') or (method != 'direct' and n_active > GMRES_MIN_STATES):
        # GMRES(m) first: its residual is monotone and it is the more robust of
        # the two. The way it fails on a generator is stagnation, the useful
        # subspace being wider than the restart window, and a short-recurrence
        # method has no restart to stagnate on, so BiCGSTAB is tried before the
        # direct solve rather than instead of it. The direct solve is cubic at
        # this size, so the second iterative attempt is cheap against what it
        # may avoid.
        QsolT_csc = sp.csc_matrix(QsolT)
        if method != 'bicgstab':
            from .gmres import ctmc_gmres
            x_gmres, gflag, _, _ = ctmc_gmres(QsolT_csc, b)
            if gflag == 0:
                p = np.zeros(n)
                p[active_idx] = x_gmres
                total = p.sum()
                return p / total if total > 0 else np.ones(n) / n
        from .bicgstab import ctmc_bicgstab
        x_bicg, bflag, _, _ = ctmc_bicgstab(QsolT_csc, b)
        if bflag == 0:
            p = np.zeros(n)
            p[active_idx] = x_bicg
            total = p.sum()
            return p / total if total > 0 else np.ones(n) / n

    if is_sparse:
        # Sparse direct solve, the counterpart of MATLAB's sparse backslash and
        # the very operation the memory gate calibrates itself on. A generator
        # this large is never densified, so a factorization that fails leaves
        # the NaN the caller already treats as "no unique solution" -- there is
        # no dense rank check or LAPACK retry to fall through to.
        try:
            candidate = splu(csc_matrix(QsolT)).solve(b)
            if np.all(np.isfinite(candidate)):
                pi_active = candidate
        except (RuntimeError, ValueError):
            pass  # Leave as NaN - will trigger fallback in caller
    else:
        # see _kb/03-api-layer.md for rationale
        rcond_threshold = 1e-10
        fast_pi = None
        try:
            # A reducible generator factors with an exactly zero pivot; that is the case
            # the rcond gate below exists to reject, so scipy's LinAlgWarning is expected
            # here and carries no information the gate does not already act on.
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', LinAlgWarning)
                lu, piv = linalg.lu_factor(QsolT)
            anorm = linalg.norm(QsolT, 1)
            rcond, _info = linalg.lapack.dgecon(lu, anorm)
            if rcond > rcond_threshold:
                candidate = linalg.lu_solve((lu, piv), b)
                if np.all(np.isfinite(candidate)):
                    fast_pi = candidate
        except LinAlgError:
            fast_pi = None

        if fast_pi is not None:
            pi_active = fast_pi
        else:
            qsol_rank = np.linalg.matrix_rank(QsolT)
            if qsol_rank < n_active:
                # Matrix is singular - return NaN to trigger fallback in caller
                # (matches MATLAB ctmc_solve behavior for reducible generators)
                p = np.zeros(n)
                p[active_idx] = pi_active  # NaN values
                return p

            try:
                pi_active = np.linalg.solve(QsolT, b)
            except np.linalg.LinAlgError:
                pass  # Leave as NaN - will trigger fallback in caller

    # If solution has NaN, try weakly connected component decomposition
    # (matches JAR lines 159-201)
    if np.any(np.isnan(pi_active)):
        # Already checked components above and found only 1, so just return NaN
        p = np.zeros(n)
        p[active_idx] = pi_active
        return p

    # Map back to full state space
    p = np.zeros(n)
    p[active_idx] = pi_active

    # see _kb/03-api-layer.md for rationale
    if p.sum() > 0:
        p /= p.sum()
    else:
        p = np.ones(n) / n

    return p


def ctmc_sens(Q: np.ndarray, dQ: np.ndarray,
              pi: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Sensitivity of the steady-state distribution of a CTMC to a scalar
    parameter theta, given the generator Q, its derivative dQ = dQ/dtheta,
    and the steady-state vector pi.

    Differentiating the balance equations pi*Q = 0 and pi*e = 1 with respect
    to theta gives the linear system

      (dpi/dtheta) * Q = -pi * (dQ/dtheta),   sum_i dpi_i/dtheta = 0,

    i.e. Trivedi and Bobbio (2017), Eq. (9.81). The system has the same
    coefficient matrix as the steady-state solve itself, so obtaining a
    sensitivity costs one extra solve against a matrix that is already
    assembled. The normalization replaces one row of the singular Q',
    exactly as in the steady-state solve.

    Args:
        Q: Generator matrix (n x n)
        dQ: Derivative of the generator with respect to theta (n x n)
        pi: Steady-state distribution (1 x n); computed if omitted

    Returns:
        Derivative of the steady-state distribution (1D array of length n)
    """
    Q = np.asarray(Q.todense() if issparse(Q) else Q, dtype=np.float64)
    dQ = np.asarray(dQ.todense() if issparse(dQ) else dQ, dtype=np.float64)
    n = Q.shape[0]
    if pi is None:
        pi = ctmc_solve(Q)
    pi = np.asarray(pi, dtype=np.float64).flatten()

    if dQ.shape != Q.shape:
        raise ValueError("dQ must have the same size as Q")

    # Right-hand side of Eq. (9.81)
    b = -pi @ dQ

    # Solve dpi * Q = b subject to sum(dpi) = 0. Transpose to column form and
    # replace the last equation by the normalization, mirroring ctmc_solve.
    A = Q.T.copy()
    A[n - 1, :] = 1.0
    b = b.flatten().copy()
    b[n - 1] = 0.0

    return np.linalg.solve(A, b)


def ctmc_transient_sens(Q: np.ndarray, dQ: np.ndarray,
                        pi0: Optional[np.ndarray] = None,
                        t0: Optional[float] = None,
                        t1: Optional[float] = None
                        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Sensitivity of the transient distribution of a CTMC to a scalar parameter
    theta, given the generator Q and its derivative dQ = dQ/dtheta.

    Differentiating the forward equations d pi(t)/dt = pi(t) Q with respect to
    theta, and assuming the initial vector does not depend on theta, gives

      d/dt (dpi(t)/dtheta) = (dpi(t)/dtheta) Q + pi(t) (dQ/dtheta),
      dpi(0)/dtheta = 0,

    i.e. Trivedi and Bobbio (2017), Eq. (9.82). The state and its sensitivity
    are integrated as one augmented system of size 2n, since the sensitivity
    equation is driven by pi(t) and the two cannot be advanced separately.

    Args:
        Q: Generator matrix (n x n)
        dQ: Derivative of the generator with respect to theta (n x n)
        pi0: Initial distribution (length n); uniform if None
        t0: Initial time; 0 if omitted
        t1: Final time

    Returns:
        (dpi, pi, t) with dpi the sensitivity of the distribution at each time
        point (len(t), n), pi the distribution at each time point (len(t), n)
        and t the vector of time points.

    References:
        Original MATLAB: matlab/src/api/mc/ctmc_transient_sens.m
    """
    Q = np.asarray(Q.todense() if issparse(Q) else Q, dtype=np.float64)
    dQ = np.asarray(dQ.todense() if issparse(dQ) else dQ, dtype=np.float64)
    n = Q.shape[0]

    # MATLAB's trailing-argument forms: (Q,dQ,t1) and (Q,dQ,pi0,t1)
    if t1 is None:
        if t0 is None:
            t1 = float(np.asarray(pi0).ravel()[0]) if pi0 is not None else None
            pi0 = None
            t0 = 0.0
        else:
            t1 = float(t0)
            t0 = 0.0
    if t0 is None:
        t0 = 0.0
    if t1 is None:
        raise ValueError("ctmc_transient_sens requires a final time t1")
    if pi0 is None:
        pi0 = np.ones(n) / n
    pi0 = np.asarray(pi0, dtype=np.float64).ravel()
    if dQ.shape != Q.shape:
        raise ValueError("dQ must have the same size as Q")

    # Augmented state v = [pi, dpi], with dpi(0) = 0 since pi(0) does not
    # depend on theta
    v0 = np.concatenate([pi0, np.zeros(n)])

    def augmented_ode(_t, v):
        p = v[:n]
        s = v[n:]
        return np.concatenate([p @ Q, s @ Q + p @ dQ])

    # RK23 is the scipy counterpart of MATLAB's ode23, at its default tolerances
    from scipy.integrate import solve_ivp
    sol = solve_ivp(augmented_ode, [float(t0), float(t1)], v0, method='RK23',
                    rtol=1e-3, atol=1e-6)
    if not sol.success:
        raise LineNumericalError("ctmc_transient_sens: integration failed: %s" % sol.message, error_id='LINE:numerical:Integration')

    t = np.asarray(sol.t, dtype=np.float64)
    v = np.asarray(sol.y, dtype=np.float64).T
    pi = v[:, :n]
    dpi = v[:, n:]
    return dpi, pi, t


def ctmc_solve_reducible(Q: np.ndarray, pin: Optional[np.ndarray] = None) -> np.ndarray:
    """
    Solve reducible CTMCs by converting to DTMC via uniformization.

    Port of MATLAB ctmc_solve_reducible.m, which is a thin delegate to
    dtmc_solve_reducible(ctmc_randomization(Q), pin, tol=1e-12). The whole
    convention for a reducible chain therefore lives in dtmc_solve_reducible:
    the limiting vector of a chain with several closed communicating classes is
    NOT unique, and it is resolved by starting uniformly over the SCCs and
    propagating through the lumped limiting matrix (so, when every SCC is
    closed, each class carries equal weight).

    This formerly delegated to ctmc_solve, which just returns whichever null
    vector the linear solver happens to land on -- for two closed classes that
    is all the mass on the first, disagreeing with MATLAB and the JAR.

    Args:
        Q: Infinitesimal generator matrix (possibly reducible)
        pin: Initial probability vector, or None when not available

    Returns:
        Steady-state probability vector
    """
    # Deferred import: dtmc imports ctmc at module level, so a top-level import
    # here would be circular.
    from .dtmc import dtmc_solve_reducible, dtmc_makestochastic

    Q = np.asarray(Q, dtype=np.float64)
    n = Q.shape[0]
    if n == 1:
        return np.array([1.0])

    # see _kb/03-api-layer.md for rationale
    qmax = np.max(np.abs(Q))
    q = 1.05 * qmax if qmax > 0 else 1.0
    P = np.eye(n) + Q / q
    P = dtmc_makestochastic(P)

    return dtmc_solve_reducible(P, pin)


def _lstsq_any(A, b):
    """Least-squares solve of A x = b for a dense or sparse A.

    The fallback when the transient block of a reducible generator is too
    ill-conditioned to factor. LSQR is the sparse counterpart of numpy's
    dense lstsq: both minimize ||Ax - b||_2 and both answer on a rank-deficient
    A, which is the case this path exists for.
    """
    if issparse(A):
        return lsqr(csc_matrix(A), np.asarray(b, dtype=np.float64).ravel())[0]
    return np.linalg.lstsq(A, b, rcond=None)[0]


def _factor_or_false(A):
    """LU factorization of A, or False when A is too ill-conditioned to use.

    Same rcond gate as ctmc_solve: lu_factor accepts an exactly singular matrix
    and only warns, so the condition number is what decides, not an exception.
    A SPARSE A is factorized by SuperLU instead: there is no dgecon for it, and
    it raises on an exactly singular matrix rather than warning, so the
    exception is what the gate reads.
    """
    if issparse(A):
        try:
            return splu(csc_matrix(A))
        except (RuntimeError, ValueError):
            return False
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', LinAlgWarning)
            lu, piv = linalg.lu_factor(A)
    except LinAlgError:
        return False
    rcond, _info = linalg.lapack.dgecon(lu, linalg.norm(A, 1))
    if not np.isfinite(rcond) or rcond <= 1e-10:
        return False
    return (lu, piv)


def ctmc_solve_reducible_blkdecomp(
    Q: np.ndarray,
    pin: Optional[np.ndarray] = None
) -> np.ndarray:
    """
    Solve reducible CTMCs via direct block decomposition on the generator.

    Algorithm:
      1. Decompose states into transient and recurrent classes via SCC
      2. For transient states: solve sojourn * Q_tt = -p0_t for expected sojourn
      3. Compute hitting probabilities: hit = sojourn * Q_ta + p0_r
      4. For each recurrent class: solve pi_c * Q_cc = 0, scale by hitting prob

    This avoids the randomization to DTMC used in ctmc_solve_reducible.

    Args:
        Q: Infinitesimal generator matrix (possibly reducible)
        pin: Initial probability distribution (optional)

    Returns:
        Steady-state probability vector
    """
    # Same dense ceiling as ctmc_solve: at or below it a sparse generator is
    # densified once and every step below is the one a dense caller takes;
    # above it the blocks, the factorization and the SCC scan all stay sparse.
    is_sparse = issparse(Q)
    if is_sparse and Q.shape[0] <= DENSE_SOLVE_MAX_STATES:
        Q = np.asarray(Q.todense(), dtype=np.float64)
        is_sparse = False
    elif is_sparse:
        Q = Q.tocsr().astype(np.float64)
    else:
        Q = np.asarray(Q, dtype=np.float64)
    N = Q.shape[0]

    if N == 1:
        return np.array([1.0])

    # Ensure valid generator
    Q = ctmc_makeinfgen(Q)

    # Find strongly connected components
    # arc by MAGNITUDE, never by sign: an ME generator embeds genuinely negative off-diagonals -- see _kb/11-conventions-and-gotchas.md
    if is_sparse:
        Adj = Q - diags(Q.diagonal())
        Adj.eliminate_zeros()
        arcs = abs(Adj) > GlobalConstants.ArcTol
    else:
        Adj = Q.copy()
        np.fill_diagonal(Adj, 0.0)
        arcs = np.abs(Adj) > GlobalConstants.ArcTol
    numSCC, scc = connected_components(
        csc_matrix(arcs), directed=True, connection='strong',
        return_labels=True
    )

    # Irreducible case
    if numSCC == 1:
        return ctmc_solve(Q)

    scc_idx = [np.where(scc == i)[0] for i in range(numSCC)]

    # Classify SCCs as recurrent (no outgoing edges) or transient
    if is_sparse:
        # Same quantity as the dense loop below -- the mass on the arcs that
        # LEAVE each SCC -- read off the stored entries in one pass instead of
        # taking numSCC row slices per state.
        _coo = Adj.tocoo()
        _leaves = scc[_coo.row] != scc[_coo.col]
        outgoing = np.zeros(numSCC)
        np.add.at(outgoing, scc[_coo.row[_leaves]], _coo.data[_leaves])
        isrec = outgoing < 1e-10
    else:
        isrec = np.zeros(numSCC, dtype=bool)
        for i in range(numSCC):
            states_i = scc_idx[i]
            outgoing = 0.0
            for s in states_i:
                for j in range(numSCC):
                    if j != i:
                        outgoing += np.sum(Adj[s, scc_idx[j]])
            isrec[i] = outgoing < 1e-10

    trans_scc_ids = np.where(~isrec)[0]
    rec_scc_ids = np.where(isrec)[0]

    # Gather ordered state indices
    trans_states = np.sort(np.concatenate([scc_idx[i] for i in trans_scc_ids])
                           ) if len(trans_scc_ids) > 0 else np.array([], dtype=int)
    rec_states = np.sort(np.concatenate([scc_idx[i] for i in rec_scc_ids])
                         ) if len(rec_scc_ids) > 0 else np.array([], dtype=int)
    nt = len(trans_states)
    nr = len(rec_states)

    # Extract Q sub-blocks
    Q_tt = None
    Q_ta = None
    if nt > 0 and nr > 0:
        Q_tt = Q[np.ix_(trans_states, trans_states)]
        Q_ta = Q[np.ix_(trans_states, rec_states)]

    # Both blocks below are solved once per SCC start vector, and _absorb_limiting
    # is called numSCC times. Neither the transient factorization nor a recurrent
    # class's stationary vector depends on p0, so both are computed on first use
    # and reused; recomputing them per call makes the unseeded path quadratic in
    # the number of SCCs (measured at 1302s on sdroute_twoclasses_closed, 439
    # SCCs, against 900s of budget in the JSON parity harness).
    #
    # lu_tt[0] is the (lu, piv) pair; False marks Q_tt.T as too ill-conditioned
    # to factor, sending every right-hand side to the least-squares fallback the
    # LinAlgError branch used to reach when each call re-solved from scratch.
    lu_tt = [None]
    rec_stat = {}           # recurrent SCC id -> its stationary vector

    def _absorb_limiting(p0: np.ndarray) -> np.ndarray:
        """Limiting distribution reached from p0: the mass absorbed in each recurrent
        class (BSCC) redistributed over that class by its own stationary vector.
        Transient states receive zero."""
        piv = np.zeros(N)

        # Absorption probabilities into the recurrent states
        hit = np.zeros(nr)
        if nt > 0 and Q_tt is not None and Q_ta is not None:
            p0_t = p0[trans_states]
            if np.any(np.abs(p0_t) > 0):
                # Solve sojourn * Q_tt = -p0_t, i.e. Q_tt' * sojourn' = -p0_t'
                # Q_tt is non-singular (Hurwitz) for transient states
                # Above the dispatch threshold the transient block is what
                # the direct factorization cannot hold; it stays the fallback.
                sojourn = None
                if Q_tt.shape[0] > GMRES_MIN_STATES:
                    from .gmres import ctmc_gmres
                    x_gmres, gflag, _, _ = ctmc_gmres(Q_tt.T, -p0_t)
                    if gflag == 0:
                        sojourn = x_gmres
                    else:
                        # Short-recurrence retry before the cubic factorization,
                        # as in ctmc_solve.
                        from .bicgstab import ctmc_bicgstab
                        x_bicg, bflag, _, _ = ctmc_bicgstab(Q_tt.T, -p0_t)
                        if bflag == 0:
                            sojourn = x_bicg
                if sojourn is None:
                    if lu_tt[0] is None:
                        lu_tt[0] = _factor_or_false(Q_tt.T)
                    if lu_tt[0] is False:
                        sojourn = _lstsq_any(Q_tt.T, -p0_t)
                    else:
                        sojourn = (lu_tt[0].solve(-p0_t) if is_sparse
                                   else linalg.lu_solve(lu_tt[0], -p0_t))
                        if not np.all(np.isfinite(sojourn)):
                            sojourn = _lstsq_any(Q_tt.T, -p0_t)
                hit = (np.asarray(Q_ta.T @ sojourn).ravel() if is_sparse
                       else sojourn @ Q_ta)

        # Add initial mass already in recurrent states
        hit = hit + p0[rec_states]

        # Solve steady state per recurrent class, scaled by hitting probability
        for c in rec_scc_ids:
            idx_c = scc_idx[c]
            loc = np.searchsorted(rec_states, idx_c)
            reachprob = np.sum(hit[loc])
            if reachprob < 1e-15:
                continue
            if len(idx_c) == 1:
                # Absorbing state: hitting probability IS the final probability
                piv[idx_c[0]] = reachprob
            else:
                stat_c = rec_stat.get(c)
                if stat_c is None:
                    stat_c = ctmc_solve(Q[np.ix_(idx_c, idx_c)])
                    rec_stat[c] = stat_c
                piv[idx_c] = stat_c * reachprob

        return piv

    # Per-SCC limiting distributions, each from a uniform start within its SCC
    pis = np.zeros((numSCC, N))
    for s in range(numSCC):
        p0 = np.zeros(N)
        p0[scc_idx[s]] = 1.0 / len(scc_idx[s])
        pis[s, :] = _absorb_limiting(p0)

    if pin is None:
        # No initial vector: mix the uniform-start rows, weighting the SCCs equally.
        # An SCC holding a state whose column of Q is entirely zero is EXCLUDED: such
        # a state has no transition in and none out, so it is isolated and carries no
        # dynamics to start from. (Not the same as absorbing, which has incoming
        # transitions and a zero off-diagonal ROW.)
        pinl = np.ones(numSCC)
        col_sums = (np.asarray(abs(Q).sum(axis=0)).ravel() if is_sparse
                    else np.sum(np.abs(Q), axis=0))
        for j in np.where(col_sums < 1e-12)[0]:
            pinl[scc[j]] = 0.0
        total_pinl = np.sum(pinl)
        if total_pinl > 0:
            pinl /= total_pinl
        else:
            pinl = np.ones(numSCC) / numSCC

        pi = np.zeros(N)
        for i in range(numSCC):
            if pinl[i] > 0:
                pi += pis[i, :] * pinl[i]

        # Special case: single transient SCC without explicit initial distribution
        if len(trans_scc_ids) == 1:
            pi = pis[trans_scc_ids[0], :].copy()
    else:
        # An initial vector is available, so the exact absorption probabilities can be
        # computed from it directly. Lumping pin onto its SCCs and mixing the pis rows
        # would instead assume a uniform start within each SCC, which differs from the
        # truth whenever pin puts mass on a transient SCC holding more than one state
        # (states of the same transient SCC reach the recurrent classes with different
        # probabilities).
        p0 = np.asarray(pin, dtype=np.float64).ravel().copy()
        total0 = np.sum(p0)
        if total0 > 0:
            p0 = p0 / total0
        pi = _absorb_limiting(p0)

    # Normalize
    total = np.sum(pi)
    if total > 0:
        pi /= total

    return pi


def ctmc_transient(
    Q: np.ndarray,
    initial_dist: np.ndarray,
    time_points: Union[float, np.ndarray],
    method: str = 'expm',
    epsilon: float = 1e-6,
    delta: float = 1e-12
) -> np.ndarray:
    """
    Compute transient probabilities of a CTMC.

    Calculates time-dependent state probabilities π(t) for
    specified time points using matrix exponential methods.

    Args:
        Q: Infinitesimal generator matrix
        initial_dist: Initial probability distribution π(0)
        time_points: Array of time points to evaluate, or single time value
        method: 'expm' for matrix exponential, 'ode' for ODE solver, 'fau' for
            fast adaptive uniformization (ctmc_fau) MARCHED over the grid
        epsilon: 'fau' only, total probability mass the whole grid may discard;
            it is divided by the number of steps, each step removing mass and
            none putting any back, so the accumulated defect stays below it
        delta: 'fau' only, occupancy below which a state is dropped

    Returns:
        Transient probabilities at each time point.
        Shape: (len(time_points), n) if multiple times, (n,) if single time
    """
    # expm and the ODE right-hand side are dense kernels, so a sparse
    # generator is converted once here rather than inside the time loop.
    Q = np.asarray(Q.todense() if issparse(Q) else Q, dtype=np.float64)
    initial_dist = np.asarray(initial_dist, dtype=np.float64).flatten()

    if np.isscalar(time_points):
        time_points = np.array([time_points])
        single_time = True
    else:
        time_points = np.asarray(time_points)
        single_time = False

    n = Q.shape[0]
    results = np.zeros((len(time_points), n))

    if method == 'fau':
        # Fast adaptive uniformization, marched: pi(t_{k+1}) comes from pi(t_k)
        # over the step rather than from pi(0) over the whole horizon, which is
        # what keeps the cost proportional to the grid instead of quadratic in
        # it. Unlike the two branches below, the trajectory is therefore
        # sequential and the grid must be non-decreasing.
        from .fau import ctmc_fau
        if np.any(np.diff(np.asarray(time_points, dtype=np.float64)) < 0.0):
            raise ValueError("ctmc_transient: method 'fau' marches the grid, "
                             "which must be non-decreasing")
        eps_step = epsilon / max(1, len(time_points) - 1)
        cur = initial_dist
        prev_t = 0.0
        for i, t in enumerate(time_points):
            dt = float(t) - prev_t
            if dt > 0.0:
                cur, _ = ctmc_fau(cur, Q, dt, eps_step, delta)
            results[i] = cur
            prev_t = float(t)
    elif method == 'expm':
        # Use matrix exponential: π(t) = π(0) * exp(Qt)
        for i, t in enumerate(time_points):
            if t == 0:
                results[i] = initial_dist
            else:
                expQt = linalg.expm(Q * t)
                results[i] = initial_dist @ expQt
    else:
        # Use ODE solver: dπ/dt = π * Q
        from scipy.integrate import solve_ivp
        def ode_func(t, pi):
            return pi @ Q

        for i, t in enumerate(time_points):
            if t == 0:
                results[i] = initial_dist
            else:
                sol = solve_ivp(
                    ode_func, [0, t], initial_dist,
                    method='LSODA', dense_output=False
                )
                results[i] = sol.y[:, -1]

    return results[0] if single_time else results


def ctmc_transient_ode23(Q, pi0, t0, t1, rtol=1e-3, atol=1e-6):
    """
    pi(t) of d pi/dt = pi Q by MATLAB's ode23, on the integrator's own steps.

    The non-stiff branch of matlab/lib/kpctoolbox/mc/ctmc_transient.m, which
    SolverCTMC's transient reaches with options.stiff false: the
    Bogacki-Shampine 3(2) pair with first-same-as-last, MATLAB's initial-step
    rule, step controller and default tolerances (RelTol 1e-3, AbsTol 1e-6),
    and MaxStep one tenth of the horizon. The returned grid is the accepted
    steps, so a caller that sums against it sees the reference's grid and not
    a uniform one. Same algorithm as the C++ detail::ode23 in
    cpp/include/line/api/mc/ctmc_transient.h.

    A horizon ending at Inf is cut at 100 events of the slowest rate, as the
    reference does.

    Returns:
        (t, pi): accepted instants (the first being t0) and one row of pi per
        instant.
    """
    Q = np.asarray(Q.todense() if issparse(Q) else Q, dtype=np.float64)
    y = np.asarray(pi0, dtype=np.float64).ravel().copy()
    t0 = float(t0)
    t1 = float(t1)
    if np.isinf(t1):
        nz = np.abs(Q[Q != 0])
        nz = nz[nz > 0]
        t1 = abs(100.0 / np.min(nz))
    span = t1 - t0
    if not span > 0:
        raise ValueError("ode23: the time interval must have positive length")
    hmax = span / 10.0
    threshold = atol / rtol
    eps = np.finfo(float).eps
    third = 1.0 / 3.0

    f1 = y @ Q
    h = hmax
    rh = np.max(np.abs(f1 / np.maximum(np.abs(y), threshold))) / (0.8 * rtol ** third)
    if h * rh > 1.0:
        h = 1.0 / rh

    t = t0
    tout = [t0]
    yout = [y.copy()]
    done = False
    while not done:
        hmin = 16.0 * eps * (abs(t) + 1.0)
        h = min(h, hmax)
        h = max(h, hmin)
        if 1.1 * h >= t1 - t:
            h = t1 - t
            done = True
        nofailed = True
        while True:
            f2 = (y + h * f1 / 2.0) @ Q
            f3 = (y + h * 0.75 * f2) @ Q
            ynew = y + h * (2.0 * f1 + 3.0 * f2 + 4.0 * f3) / 9.0
            f4 = ynew @ Q
            d = np.maximum(np.maximum(np.abs(y), np.abs(ynew)), threshold)
            e = (-5.0 * f1 + 6.0 * f2 + 8.0 * f3 - 9.0 * f4) / 72.0
            err = np.max(np.abs(e / d)) * abs(h)
            if not err > rtol:
                break
            if h <= hmin:
                raise LineNumericalError(
                    "ode23: step size underflow, the system is too stiff for ode23")
            fac = max(0.5, 0.8 * (rtol / err) ** third)
            h = max(h * fac, hmin)
            nofailed = False
            done = False
        t = t + h
        y = ynew
        f1 = f4  # first-same-as-last
        tout.append(t)
        yout.append(y.copy())
        if done:
            break
        # An accepted step may grow by at most five; one that failed keeps
        # its reduced size.
        if nofailed:
            if err == 0.0:
                h *= 5.0
            else:
                temp = 1.25 * (err / rtol) ** third
                h = h / temp if temp > 0.2 else h * 5.0
    return np.asarray(tout), np.vstack(yout)


def ctmc_transient_on_grid(Q, t, pi, grid):
    """
    Resample an adaptive transient (t, pi) onto the instants GRID.

    MATLAB's ctmc_transient passes options.timestep to ode23 as its tspan, and
    ode23 then reports its own dense output there without changing the steps
    it takes. That dense output is the cubic Hermite interpolant of the
    bracketing pair with the exact derivatives pi Q, which is what this
    evaluates; the C++ ctmc_transient_on_grid does the same.
    """
    Q = np.asarray(Q.todense() if issparse(Q) else Q, dtype=np.float64)
    t = np.asarray(t, dtype=np.float64)
    pi = np.asarray(pi, dtype=np.float64)
    grid = np.asarray(grid, dtype=np.float64).ravel()
    dpi = pi @ Q
    out = np.zeros((len(grid), pi.shape[1]))
    for g, x in enumerate(grid):
        k = int(np.searchsorted(t, x, side='right')) - 1
        k = min(max(k, 0), len(t) - 2) if len(t) > 1 else 0
        if len(t) == 1:
            out[g] = pi[0]
            continue
        h = t[k + 1] - t[k]
        s = (x - t[k]) / h
        h00 = 2 * s ** 3 - 3 * s ** 2 + 1
        h10 = s ** 3 - 2 * s ** 2 + s
        h01 = -2 * s ** 3 + 3 * s ** 2
        h11 = s ** 3 - s ** 2
        out[g] = h00 * pi[k] + h10 * h * dpi[k] + h01 * pi[k + 1] + h11 * h * dpi[k + 1]
    return out


def ctmc_timeaverage(pi0: np.ndarray, Q: np.ndarray, t: float,
                     tol: float = 1e-12, maxiter: int = -1):
    """
    Time-averaged transient distribution of a CTMC over [0, t] via uniformization.

    Companion of the endpoint pi0*exp(Q*t); additionally returns the time average

        piTimeAvg = pi0 * (1/t) * \\int_0^t exp(Q*tau) d(tau)

    as well as the endpoint piExit = pi0*exp(Q*t), both from the same Jensen
    uniformization series. Used by the SolverENV state-vector analyzer
    (deterministic-sojourn option). Mirrors matlab ctmc_timeaverage.m, including
    the horizon splitting that keeps exp(-q*t) from underflowing and the
    adaptive truncation depth (maxiter <= 0).

    Returns:
        (piTimeAvg, piExit) as 1D arrays.
    """
    Q = np.asarray(Q, dtype=np.float64)
    pi0 = np.asarray(pi0, dtype=np.float64).ravel()
    n = Q.shape[0]
    q = 1.1 * np.max(np.abs(np.diag(Q)))
    qt = q * t

    # Split the horizon into equal segments with q*tSeg below the underflow
    # bound (exp(-745) == 0): the integral over [0,t] is the sum of segment
    # integrals, each started from the previous segment's endpoint
    MAXQT = 500.0
    if qt > MAXQT:
        n_seg = int(np.ceil(qt / MAXQT))
        t_seg = t / n_seg
        pi_cur = pi0.copy()
        integral = np.zeros(n)
        for _ in range(n_seg):
            avg_seg, pi_cur = ctmc_timeaverage(pi_cur, Q, t_seg, tol, maxiter)
            integral = integral + t_seg * np.asarray(avg_seg).ravel()
        return integral / t, pi_cur

    if maxiter <= 0:
        # The Poisson(q*t) mass concentrates around q*t with spread
        # O(sqrt(q*t)); a fixed cap silently truncates the series
        maxiter = max(100, int(np.ceil(qt + 10 * np.sqrt(qt) + 20)))

    Qs = np.eye(n) + Q / q

    # Number of Poisson terms needed (right-tail below tol), as in ctmc_uniformization
    s = 1.0
    r = 1.0
    kmax = 1
    for k in range(1, maxiter + 1):
        r = r * qt / k
        s += r
        kmax = k
        if 1 - np.exp(-qt) * s <= tol:
            break

    w = np.exp(-qt)   # Poisson PMF w_0
    W = w             # Poisson CDF W_0
    P = pi0.copy()    # pi0*P^0
    piExit = w * P
    piIntSum = max(1 - W, 0.0) * P
    for j in range(1, kmax + 1):
        P = P @ Qs
        w = w * qt / j
        W += w
        piExit = piExit + w * P
        piIntSum = piIntSum + max(1 - W, 0.0) * P
    piTimeAvg = piIntSum / qt
    return piTimeAvg, piExit


def _accumulate_interval(v, Ps, q, h, tol, maxiter):
    """Integral of v*exp(Q*s) over [0, h], endpoint v*exp(Q*h) and truncation depth."""
    MAXQT = 500.0
    if h == 0:
        return np.zeros_like(v), v.copy(), 0
    if q == 0:
        return h * v, v.copy(), 0
    qt = q * h
    if qt > MAXQT:
        n_seg = int(np.ceil(qt / MAXQT))
        hs = h / n_seg
        Lh = np.zeros_like(v)
        cur = v
        kmax = 0
        for _ in range(n_seg):
            dL, cur, K = _accumulate_interval(cur, Ps, q, hs, tol, maxiter)
            Lh = Lh + dL
            kmax = max(kmax, K)
        return Lh, cur, kmax
    if maxiter <= 0:
        maxiter = max(100, int(np.ceil(qt + 10 * np.sqrt(qt) + 20)))
    # Truncation depth: Poisson tail and integral mass both within tol
    w = np.exp(-qt)
    tail = -np.expm1(-qt)
    S = tail
    K = 0
    while K < maxiter and not (tail <= tol and (qt - S) <= tol * qt):
        K += 1
        w = w * qt / K
        tail = max(tail - w, 0.0)
        S += tail
    w = np.exp(-qt)
    tail = -np.expm1(-qt)
    P = v.copy()
    v_end = w * P
    Lsum = tail * P
    for j in range(1, K + 1):
        P = np.asarray(P @ Ps).ravel()
        w = w * qt / j
        tail = max(tail - w, 0.0)
        v_end = v_end + w * P
        Lsum = Lsum + tail * P
    # The truncated series loses at most tol of the mass of v; restoring it
    # keeps that loss from compounding over the segments of a long horizon
    sv = v.sum()
    se = v_end.sum()
    if se != 0 and sv != 0:
        v_end = v_end * (sv / se)
    return Lsum / q, v_end, K


def ctmc_accumulated(pi0, Q, t, tol: float = 1e-12, maxiter: int = -1):
    """
    Accumulated state occupancy of a CTMC over [0, t] by uniformisation.

    L(t) = \\int_0^t pi0*exp(Q*s) ds, so L(t) @ r is the expected reward
    E[\\int_0^t r(X(s)) ds] accumulated by a rate-reward vector r, L(t) @ r / t
    its time average (the interval availability for an up-state indicator),
    and sum(L(t)) = t (Reibman and Trivedi 1989; Haverkort 1998, sec. 15.2.4).
    Mirrors matlab ctmc_accumulated.m.

    Several nondecreasing time points are marched one interval at a time,
    L(t1+t2) = L(t1) + \\int_0^t2 pi(t1)*exp(Q*s) ds. On an interval of length
    h, with q = 1.1*max|q_ii| and P = I + Q/q as in ctmc_uniformization,
    \\int_0^h v*exp(Q*s) ds = (1/q) sum_j (1 - W_j(qh)) v*P^j, truncated at the
    first K where the Poisson tail 1-W_K and the relative integral mass left
    out, (qh - sum_{j<=K}(1-W_j))/(qh), are both at most tol. Intervals with
    qh > 500 are split into equal segments, as in ctmc_timeaverage, and each
    segment endpoint is rescaled to the mass of its starting vector so that
    truncation loss does not compound.

    Args:
        pi0: initial distribution (n entries)
        Q: infinitesimal generator
        t: scalar or nondecreasing nonnegative time points
        tol: truncation tolerance
        maxiter: cap on the truncation depth per segment (<= 0 selects
            max(100, ceil(qh + 10*sqrt(qh) + 20)), the ctmc_uniformization rule)

    Returns:
        (L, piT, kmax): L and piT are (len(t), n) arrays of accumulated occupancy
        and transient distribution; kmax is the deepest truncation used.
    """
    tv = np.atleast_1d(np.asarray(t, dtype=np.float64)).ravel()
    if tv.size == 0 or not np.all(np.isfinite(tv)) or np.any(tv < 0) or np.any(np.diff(tv) < 0):
        raise ValueError("t must be a nonempty vector of finite, nonnegative, nondecreasing time points")
    if issparse(Q):
        Qd = Q.tocsr().astype(np.float64)
        diagQ = Qd.diagonal()
    else:
        Qd = np.asarray(Q, dtype=np.float64)
        diagQ = np.diag(Qd)
    n = Qd.shape[0]
    v = np.asarray(pi0, dtype=np.float64).ravel().copy()
    if v.size != n:
        raise ValueError("pi0 has %d entries but Q has %d states" % (v.size, n))
    q = 1.1 * float(np.max(np.abs(diagQ))) if n > 0 else 0.0
    if q > 0:
        Ps = (sp.identity(n, format='csr') + sp.csr_matrix(Qd) / q).tocsr()
    else:
        Ps = None
    L = np.zeros((tv.size, n))
    piT = np.zeros((tv.size, n))
    acc = np.zeros(n)
    tprev = 0.0
    kmax = 0
    for k, tk in enumerate(tv):
        dL, v, K = _accumulate_interval(v, Ps, q, tk - tprev, tol, maxiter)
        acc = acc + dL
        kmax = max(kmax, K)
        L[k, :] = acc
        piT[k, :] = v
        tprev = tk
    return L, piT, kmax


def ctmc_randomization(
    Q: np.ndarray,
    q: Optional[float] = None
) -> Tuple[np.ndarray, float]:
    """
    Randomize (uniformize) a CTMC generator into a DTMC.

    The randomized DTMC has transition matrix P = I + Q/q, where q is the
    randomization rate; it carries the same stationary vector as Q. Same name
    and meaning as MATLAB ctmc_randomization and as the kpctoolbox twin
    line_solver.lib.kpctoolbox.mc.ctmc_randomization. For the transient
    distribution by Jensen's method see ctmc_uniformization.

    Args:
        Q: Infinitesimal generator matrix
        q: Randomization rate (optional, auto-computed as max exit rate)

    Returns:
        (P, q): the randomized transition matrix and the rate used
    """
    Q = np.asarray(Q, dtype=np.float64)

    if q is None:
        # Use max exit rate (max |diagonal|)
        q = -np.min(np.diag(Q))
        if q <= 0:
            q = 1.0

    n = Q.shape[0]
    P = np.eye(n) + Q / q

    return P, q


def ctmc_uniformization(
    pi0: np.ndarray,
    Q: np.ndarray,
    time_points: Union[float, np.ndarray],
    precision: float = 1e-10
) -> np.ndarray:
    """
    Transient distribution of a CTMC by uniformization (Jensen's method).

    Numerically stable and free of matrix exponentials: the CTMC is randomized
    into a DTMC and the distribution is the Poisson-weighted sum of its powers.
    Argument order follows MATLAB ctmc_uniformization(pi0, Q, t) and the
    kpctoolbox twin; for the randomized matrix itself see ctmc_randomization.

    Args:
        pi0: Initial probability distribution
        Q: Infinitesimal generator matrix
        time_points: Time point, or array of time points, to evaluate
        precision: Numerical precision for truncation (Poisson tail)

    Returns:
        Transient probabilities: shape (len(time_points), n), or (n,) when a
        single time point is given.
    """
    Q = np.asarray(Q, dtype=np.float64)
    pi0 = np.asarray(pi0, dtype=np.float64).flatten()
    scalar_time = np.isscalar(time_points) or np.asarray(time_points).ndim == 0
    time_points = np.atleast_1d(np.asarray(time_points, dtype=np.float64))

    n = Q.shape[0]

    # Randomization rate
    lambda_rate = -np.min(np.diag(Q))
    if lambda_rate <= 0:
        lambda_rate = 1.0

    # Randomized transition matrix
    P = np.eye(n) + Q / lambda_rate

    results = np.zeros((len(time_points), n))

    for idx, t in enumerate(time_points):
        if t == 0:
            results[idx] = pi0
            continue

        # Compute Poisson probabilities and truncation point
        q = lambda_rate * t

        # Find truncation point k_max such that sum of Poisson tail < precision
        from scipy.stats import poisson
        k_max = int(poisson.ppf(1 - precision, q)) + 10

        # Compute Poisson probabilities
        poisson_probs = poisson.pmf(np.arange(k_max + 1), q)

        # Compute pi(t) = sum_k P(N(t)=k) * pi(0) * P^k
        pi_t = np.zeros(n)
        pi_k = pi0.copy()  # pi(0) * P^0 = pi(0)

        for k in range(k_max + 1):
            pi_t += poisson_probs[k] * pi_k
            pi_k = pi_k @ P  # pi(0) * P^(k+1)

        results[idx] = pi_t

    return results[0] if scalar_time else results


def ctmc_stochcomp(
    Q: np.ndarray,
    I: Optional[np.ndarray] = None
) -> Dict[str, np.ndarray]:
    """
    Compute stochastic complement of CTMC.

    Reduces the CTMC by eliminating states not in I while preserving
    the steady-state distribution restricted to the kept states.

    Args:
        Q: Infinitesimal generator matrix
        I: States to retain (array of indices). If None, defaults to
           0..ceil(n/2)-1 (matching JAR/MATLAB).

    Returns:
        dict containing:
            - 'S': Stochastic complement (reduced generator)
            - 'Q11': Submatrix for kept states
            - 'Q12': Transitions from kept to eliminated
            - 'Q21': Transitions from eliminated to kept
            - 'Q22': Submatrix for eliminated states
            - 'T': Transient contribution matrix
            - 'X': Exit-probability matrix (-Q22)^{-1} Q21 of the eliminated
              states: X[i, j] is the probability that the chain, started in
              the i-th eliminated state, first re-enters the kept set at I[j].
              Its rows sum to one only when every eliminated state is certain
              to leave the eliminated set.
    """
    Q = np.asarray(Q, dtype=np.float64)
    n = Q.shape[0]

    if I is None:
        I = np.arange(int(np.ceil(n / 2)))
    else:
        I = np.asarray(I, dtype=int).flatten()

    keep_set = set(I.tolist())
    Ic = np.array([j for j in range(n) if j not in keep_set], dtype=int)

    if len(Ic) == 0:
        return {
            'S': Q[np.ix_(I, I)],
            'Q11': Q[np.ix_(I, I)],
            'Q12': np.zeros((len(I), 0)),
            'Q21': np.zeros((0, len(I))),
            'Q22': np.zeros((0, 0)),
            'T': np.zeros((len(I), len(I))),
            'X': np.zeros((0, len(I)))
        }

    Q11 = Q[np.ix_(I, I)]
    Q12 = Q[np.ix_(I, Ic)]
    Q21 = Q[np.ix_(Ic, I)]
    Q22 = Q[np.ix_(Ic, Ic)]

    # S = Q11 + Q12 * (-Q22)^{-1} * Q21
    Q22_neg = -Q22

    # see _kb/03-api-layer.md for rationale
    zero_diag = np.where(np.abs(np.diag(Q22_neg)) < 1e-10)[0]
    if zero_diag.size > 0:
        Q22_neg = Q22_neg.copy()
        Q22_neg[zero_diag, zero_diag] = 1.0

    # see _kb/03-api-layer.md for rationale
    T = None
    if Q22_neg.shape[0] > GMRES_MIN_STATES:
        from .gmres import ctmc_gmres_multi
        T_it, gflag = ctmc_gmres_multi(Q22_neg, Q21)
        if gflag == 0:
            T = T_it
        else:
            # Short-recurrence retry before the dense factorization, as in ctmc_solve.
            from .bicgstab import ctmc_bicgstab_multi
            T_it, bflag = ctmc_bicgstab_multi(Q22_neg, Q21)
            if bflag == 0:
                T = T_it
    if T is None:
        try:
            T = linalg.solve(Q22_neg, Q21)
        except LinAlgError:
            # see _kb/03-api-layer.md for rationale
            T = linalg.lstsq(Q22_neg, Q21)[0]

    X = T
    T = Q12 @ T
    S = Q11 + T

    return {
        'S': S,
        'Q11': Q11,
        'Q12': Q12,
        'Q21': Q21,
        'Q22': Q22,
        'T': T,
        'X': X
    }


def ctmc_timereverse(
    Q: np.ndarray,
    pi: Optional[np.ndarray] = None
) -> np.ndarray:
    """
    Compute time-reversed CTMC generator.

    The time-reversed generator Q* has elements:
    Q*_{ij} = π_j * Q_{ji} / π_i

    Args:
        Q: Original infinitesimal generator matrix
        pi: Steady-state distribution (optional, computed if None)

    Returns:
        Time-reversed generator matrix
    """
    Q = np.asarray(Q, dtype=np.float64)

    if pi is None:
        pi = ctmc_solve(Q)
    else:
        pi = np.asarray(pi, dtype=np.float64).flatten()

    n = Q.shape[0]

    Q_rev = np.zeros_like(Q)

    for i in range(n):
        for j in range(n):
            if pi[i] > 0:
                Q_rev[i, j] = pi[j] * Q[j, i] / pi[i]

    # Ensure valid generator
    Q_rev = ctmc_makeinfgen(Q_rev)

    return Q_rev


def ctmc_rand(
    n: int,
    density: float = 0.3,
    max_rate: float = 10.0
) -> np.ndarray:
    """
    Generate random CTMC generator matrix.

    Args:
        n: Number of states
        density: Sparsity density (0 to 1, default 0.3)
        max_rate: Maximum transition rate (default 10.0)

    Returns:
        Random infinitesimal generator matrix
    """
    # Generate random off-diagonal entries
    Q = np.random.rand(n, n) * max_rate

    # Apply density mask
    mask = np.random.rand(n, n) < density
    Q = Q * mask

    # Zero out diagonal
    np.fill_diagonal(Q, 0.0)

    # Make valid generator
    Q = ctmc_makeinfgen(Q)

    return Q


def ctmc_simulate(
    Q: np.ndarray,
    initial_state: int,
    max_time: float,
    max_events: int = 10000,
    seed: Optional[int] = None
) -> Dict[str, np.ndarray]:
    """
    Simulate CTMC sample path using Gillespie algorithm.

    Generates a realization of the continuous-time Markov chain
    using the next-reaction method.

    Args:
        Q: Infinitesimal generator matrix
        initial_state: Starting state (integer index)
        max_time: Maximum simulation time
        max_events: Maximum number of transitions (default: 10000)
        seed: Random seed for reproducibility (optional)

    Returns:
        dict with:
            - 'states': Array of visited states
            - 'times': Array of transition times
            - 'sojourn_times': Time spent in each state
    """
    if seed is not None:
        np.random.seed(seed)

    # A sample path reads ONE row per step, so the generator stays sparse:
    # densifying would allocate n^2 to read the handful of successors each
    # transition actually has. The walk is identical either way -- the columns
    # a row does not store carry zero probability and zero-width intervals of
    # the inverse-cdf draw.
    Q = Q.tocsr() if issparse(Q) else csr_matrix(np.asarray(Q, dtype=np.float64))
    n = Q.shape[0]
    _diag = Q.diagonal()
    _indptr, _indices, _data = Q.indptr, Q.indices, Q.data

    states = [initial_state]
    times = [0.0]
    sojourn_times = []

    current_state = initial_state
    current_time = 0.0

    for _ in range(max_events):
        # Exit rate from current state
        exit_rate = -_diag[current_state]

        if exit_rate <= 0:
            # Absorbing state
            sojourn_times.append(max_time - current_time)
            break

        # Time to next transition (exponential)
        sojourn = np.random.exponential(1.0 / exit_rate)

        if current_time + sojourn > max_time:
            sojourn_times.append(max_time - current_time)
            break

        sojourn_times.append(sojourn)
        current_time += sojourn

        # Determine next state
        _lo, _hi = _indptr[current_state], _indptr[current_state + 1]
        cols = _indices[_lo:_hi]
        rates = _data[_lo:_hi].copy()
        rates[cols == current_state] = 0.0
        probs = rates / rates.sum()
        next_state = int(np.random.choice(cols, p=probs))

        states.append(next_state)
        times.append(current_time)
        current_state = next_state

    return {
        'states': np.array(states),
        'times': np.array(times),
        'sojourn_times': np.array(sojourn_times)
    }


def ctmc_isfeasible(Q: np.ndarray, tolerance: float = 1e-10) -> bool:
    """
    Check if matrix is a valid CTMC infinitesimal generator.

    Validates:
    - Off-diagonal elements are non-negative
    - Row sums are zero
    - Diagonal elements are non-positive

    Args:
        Q: Candidate generator matrix
        tolerance: Numerical tolerance (default: 1e-10)

    Returns:
        True if matrix is valid CTMC generator
    """
    Q = np.asarray(Q)
    n = Q.shape[0]

    if Q.shape[0] != Q.shape[1]:
        return False

    # Check off-diagonal non-negative
    for i in range(n):
        for j in range(n):
            if i != j and Q[i, j] < -tolerance:
                return False

    # Check diagonal non-positive
    if np.any(np.diag(Q) > tolerance):
        return False

    # Check row sums are zero
    row_sums = Q.sum(axis=1)
    if np.any(np.abs(row_sums) > tolerance):
        return False

    return True


# ============================================================================
# State Space Generation
# ============================================================================

@dataclass
class CtmcSsgResult:
    """Result from CTMC state space generation."""
    state_space: np.ndarray  # Complete state space matrix
    state_space_aggr: np.ndarray  # Aggregated state space (per station-class)
    state_space_hashed: np.ndarray  # Hashed state indices
    node_state_space: Dict[int, np.ndarray]  # State space per node
    sn: Any  # Updated network structure


def ctmc_ssg(sn: Any, options: Optional[Dict] = None) -> CtmcSsgResult:
    """
    Generate complete CTMC state space for a queueing network.

    Creates all possible network states including those not reachable from
    the initial state. For open classes, a cutoff parameter limits the
    maximum population to keep state space finite.

    The state space is aggregated to show per-station-class job counts.

    Args:
        sn: NetworkStruct object (from getStruct())
        options: Solver options dict with fields:
            - cutoff: Population cutoff for open classes (required if open)
            - config.hide_immediate: Hide immediate transitions (default True)

    Returns:
        CtmcSsgResult containing:
            - state_space: Complete state space matrix (rows=states, cols=state components)
            - state_space_aggr: Aggregated state space (rows=states, cols=stations*classes)
            - state_space_hashed: Hashed state indices for lookup
            - node_state_space: Dictionary of per-node state spaces
            - sn: Updated network structure with space field populated

    References:
        MATLAB: matlab/src/api/mc/ctmc_ssg.m
    """
    from ..state import spaceGenerator, toMarginal

    if options is None:
        options = {}

    # Get cutoff from options
    cutoff = options.get('cutoff', None)

    # Generate state space
    state_space, state_space_hashed, sn, adj, st = spaceGenerator(sn, cutoff, options)

    # Get node state space from sn.space
    node_state_space = {}
    if hasattr(sn, 'space') and sn.space is not None:
        if isinstance(sn.space, dict):
            node_state_space = sn.space
        elif isinstance(sn.space, (list, np.ndarray)):
            for i, space in enumerate(sn.space):
                if space is not None:
                    node_state_space[i] = space

    # Set default hide_immediate
    if 'hide_immediate' not in options:
        options['hide_immediate'] = True

    # Compute aggregated state space
    nstateful = sn.nstateful if hasattr(sn, 'nstateful') else sn.nstations
    nclasses = sn.nclasses if hasattr(sn, 'nclasses') else 1

    if state_space_hashed.size > 0:
        state_space_aggr = np.zeros((state_space_hashed.shape[0], sn.nstations * nclasses))
    else:
        state_space_aggr = np.zeros((0, sn.nstations * nclasses))

    # Process states to compute aggregated representation
    sync = sn.sync if hasattr(sn, 'sync') else []
    A = len(sync) if sync else 0

    for s in range(state_space_hashed.shape[0] if state_space_hashed.size > 0 else 0):
        state = state_space_hashed[s, :] if state_space_hashed.ndim > 1 else state_space_hashed

        state_cell = {}
        for ind in range(sn.nnodes if hasattr(sn, 'nnodes') else sn.nstations):
            isstateful = sn.isstateful(ind) if hasattr(sn, 'isstateful') else True
            if isstateful:
                isf = sn.nodeToStateful[ind] if hasattr(sn, 'nodeToStateful') else ind
                if isf < len(node_state_space) and node_state_space.get(isf) is not None:
                    space_isf = node_state_space[isf]
                    state_idx = int(state[isf]) if isf < len(state) else 0
                    if state_idx < len(space_isf):
                        state_cell[isf] = space_isf[state_idx]

                isstation = sn.isstation(ind) if hasattr(sn, 'isstation') else True
                if isstation:
                    ist = sn.nodeToStation[ind] if hasattr(sn, 'nodeToStation') else ind
                    if isf in state_cell:
                        ni, nir, sir, kir = toMarginal(sn, ind, state_cell[isf])
                        start_col = ist * nclasses
                        end_col = (ist + 1) * nclasses
                        if nir.ndim == 1:
                            state_space_aggr[s, start_col:end_col] = nir
                        else:
                            state_space_aggr[s, start_col:end_col] = nir[0, :]

    return CtmcSsgResult(
        state_space=state_space,
        state_space_aggr=state_space_aggr,
        state_space_hashed=state_space_hashed,
        node_state_space=node_state_space,
        sn=sn
    )


def ctmc_ssg_reachability(sn: Any, options: Optional[Dict] = None) -> CtmcSsgResult:
    """
    Generate reachable CTMC state space for a queueing network.

    Creates only the states reachable from the initial state through valid
    transitions. This is more efficient than ctmc_ssg for networks with
    constrained reachability.

    Args:
        sn: NetworkStruct object (from getStruct())
        options: Solver options dict with fields:
            - config.hide_immediate: Hide immediate transitions (default True)

    Returns:
        CtmcSsgResult containing:
            - state_space: Reachable state space matrix
            - state_space_aggr: Aggregated state space (per station-class)
            - state_space_hashed: Hashed state indices
            - node_state_space: Dictionary of per-node state spaces
            - sn: Updated network structure

    References:
        MATLAB: matlab/src/api/mc/ctmc_ssg_reachability.m
    """
    from ..state import toMarginal
    from ..state.reachable_ssg import reachable_ssg

    if options is None:
        options = {}

    # Set default hide_immediate in config
    config = options.get('config', {})
    if 'hide_immediate' not in config:
        config['hide_immediate'] = True
        options['config'] = config

    # MATLAB: State.reachableSpaceGenerator -- only the states reachable from
    # the initial state, not the full population-lattice enumeration. The
    # after_event handlers read phasessz/mu/phi/pie, which MATLAB's getStruct
    # carries but the native struct does not populate until refreshed.
    from ..solvers.ctmc.handler import _refresh_phase_fields
    _refresh_phase_fields(sn, immediate_as_rate=True)
    state_space, state_space_aggr_r, state_space_hashed, sn = reachable_ssg(sn, options)

    # Get node state space
    node_state_space = {}
    if hasattr(sn, 'space') and sn.space is not None:
        if isinstance(sn.space, dict):
            node_state_space = sn.space
        elif isinstance(sn.space, (list, np.ndarray)):
            for i, space in enumerate(sn.space):
                if space is not None:
                    node_state_space[i] = space

    # Aggregated state space (per station-class job counts): the same
    # State.toMarginal aggregation MATLAB performs, as built by the reachable
    # generator (ctmc_ssg._build_state_space_aggr).
    nclasses = sn.nclasses if hasattr(sn, 'nclasses') else 1
    if state_space_aggr_r is not None and np.size(state_space_aggr_r) > 0:
        state_space_aggr = np.asarray(state_space_aggr_r, dtype=float)
    else:
        state_space_aggr = np.zeros((state_space_hashed.shape[0] if state_space_hashed.size > 0 else 0,
                                     sn.nstations * nclasses))

    return CtmcSsgResult(
        state_space=state_space,
        state_space_aggr=state_space_aggr,
        state_space_hashed=state_space_hashed,
        node_state_space=node_state_space,
        sn=sn
    )


def ctmc_memory_gate(log_nstates: float, force: bool = False,
                      verbose: bool = False, safety_fraction: float = 0.6) -> Tuple[bool, str]:
    """
    Hardware-aware, profiling-calibrated CTMC memory pre-gate.

    Decides whether a CTMC steady-state solve of a state space of worst-case
    size exp(log_nstates) is safe on the current host. The budget is a fraction
    of available memory; the per-state cost is calibrated by profiling sparse LU
    factorization and cached per machine.

    Args:
        log_nstates: log(number of states) in the CTMC
        force: If True, override the memory limit and proceed anyway
        verbose: If True, print calibration and memory predictions
        safety_fraction: Fraction of available memory to use as safe budget (default 0.6)

    Returns:
        Tuple (ok, msg) where:
            - ok (bool): True if solve is safe, False if memory exceeded (and force=False)
            - msg (str): Status or warning message
    """
    try:
        import psutil
        avail = psutil.virtual_memory().available
    except ImportError:
        import resource
        avail = resource.getrlimit(resource.RLIMIT_AS)[0]
        if avail <= 0:
            avail = 16 * 1024**3

    budget = safety_fraction * avail
    calib = _ctmc_get_calibration(verbose)

    log_pred = np.log(calib['alpha_mem']) + calib['beta_mem'] * log_nstates
    log_budget = np.log(max(budget, 1.0))
    pred_gb = np.exp(min(log_pred, 700)) / (1024**3)
    budget_gb = budget / (1024**3)

    if log_pred > log_budget:
        msg = (f"CTMC predicted peak memory ~{pred_gb:.2f} GB exceeds the safe "
               f"budget ~{budget_gb:.2f} GB ({100*safety_fraction:.0f}% of {avail/(1024**3):.2f} GB available). "
               f"Reduce the state space (e.g. lower cutoff), use the 'mdd' method, use another solver (MVA/NC/FLD), or "
               f"set force=True to override.")
        if not force:
            return (False, msg)
        if verbose:
            print(f"Warning (forced): {msg}")
    elif verbose and log_pred > np.log(max(0.5 * budget, 1.0)):
        print(f"CTMC predicted peak memory ~{pred_gb:.2f} GB (budget ~{budget_gb:.2f} GB).")

    return (True, "")


def _ctmc_get_calibration(verbose: bool = False) -> Dict[str, float]:
    """Get or compute calibrated power-law coefficients for memory/time prediction."""
    BYTES_PER_NZ = 16
    G1, G2 = 40, 80
    FALLBACK_ALPHA = BYTES_PER_NZ * 8
    FALLBACK_BETA = 1.3

    sig = _ctmc_machine_signature()
    cachefile = os.path.join(tempfile.gettempdir(), 'line_ctmc_calib_python.json')

    if os.path.exists(cachefile):
        try:
            with open(cachefile, 'r') as f:
                data = json.load(f)
            if data.get('sig') == sig:
                return data
        except (OSError, ValueError, AttributeError):  # unreadable or malformed cache: recalibrate
            pass

    try:
        n1, b1, t1 = _ctmc_profile_point(G1, BYTES_PER_NZ)
        n2, b2, t2 = _ctmc_profile_point(G2, BYTES_PER_NZ)
        am, bm = _ctmc_fit_power_law(n1, b1, n2, b2)
        at, bt = _ctmc_fit_power_law(n1, max(t1, 1e-9), n2, max(t2, 1e-9))
        calib = {
            'sig': sig,
            'alpha_mem': float(am),
            'beta_mem': float(bm),
            'alpha_t': float(at),
            'beta_t': float(bt),
            'timestamp': time.time()
        }
        try:
            with open(cachefile, 'w') as f:
                json.dump(calib, f)
        except OSError:  # cache is best effort; the calibration is still returned
            pass
        if verbose:
            print(f"CTMC calibration: bytes ~ {am:.3g}*N^{bm:.3f}")
        return calib
    except (ValueError, RuntimeError, MemoryError) as e:  # degenerate fit or splu failure
        if verbose:
            print(f"CTMC calibration failed ({str(e)}); using fallback model")
        return {
            'sig': sig,
            'alpha_mem': FALLBACK_ALPHA,
            'beta_mem': FALLBACK_BETA,
            'alpha_t': 0.0,
            'beta_t': 1.0,
            'timestamp': time.time()
        }


def _ctmc_machine_signature() -> str:
    """Generate a machine signature for caching calibration data."""
    ncores = os.cpu_count() or 1
    arch = platform.machine()
    return f"{arch}|{ncores}|{platform.platform()}"


def _ctmc_profile_point(g: int, bytes_per_nz: int = 16) -> Tuple[int, float, float]:
    """
    Profile sparse LU factorization on a g*g lattice generator.

    Returns: (n_states, bytes_used, time_seconds)
    """
    A = _ctmc_lattice_generator(g)
    n = A.shape[0]

    A_csc = A.tocsc()
    t0 = time.time()
    lu_result = splu(A_csc)
    elapsed = time.time() - t0

    L_nnz = lu_result.L.nnz
    U_nnz = lu_result.U.nnz
    bytes_used = bytes_per_nz * (L_nnz + U_nnz)

    return n, bytes_used, elapsed


def _ctmc_lattice_generator(g: int):
    """Create a g*g nearest-neighbor lattice generator (QBD-like structure)."""
    n = g * g
    idx = np.arange(n).reshape(g, g)

    src_list, dst_list = [], []

    for row in range(g):
        for col in range(g - 1):
            src_list.append(idx[row, col])
            dst_list.append(idx[row, col + 1])
            src_list.append(idx[row, col + 1])
            dst_list.append(idx[row, col])

    for row in range(g - 1):
        for col in range(g):
            src_list.append(idx[row, col])
            dst_list.append(idx[row + 1, col])
            src_list.append(idx[row + 1, col])
            dst_list.append(idx[row, col])

    Q = csc_matrix((np.ones(len(src_list)), (src_list, dst_list)), shape=(n, n))
    rowsum = np.array(Q.sum(axis=1)).flatten()
    Q = Q - diags(rowsum)

    return Q[:-1, :-1]


def _ctmc_fit_power_law(x1: float, y1: float, x2: float, y2: float) -> Tuple[float, float]:
    """Fit power-law coefficients: y = alpha * x^beta."""
    if x1 <= 0 or x2 <= 0 or y1 <= 0 or y2 <= 0 or x1 == x2:
        raise ValueError("Degenerate power-law fit")
    beta = np.log(y2 / y1) / np.log(x2 / x1)
    alpha = y1 / (x1 ** beta)
    return alpha, beta


__all__ = [
    'ctmc_solve',
    'ctmc_solve_reducible',
    'ctmc_solve_reducible_blkdecomp',
    'ctmc_makeinfgen',
    'ctmc_transient',
    'ctmc_timeaverage',
    'ctmc_uniformization',
    'ctmc_randomization',
    'ctmc_stochcomp',
    'ctmc_timereverse',
    'ctmc_rand',
    'ctmc_simulate',
    'ctmc_isfeasible',
    'ctmc_ssg',
    'ctmc_ssg_reachability',
    'ctmc_memory_gate',
    'CtmcSsgResult',
]

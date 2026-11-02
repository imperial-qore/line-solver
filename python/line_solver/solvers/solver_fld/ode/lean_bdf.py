"""scipy's BDF with its per-step Python overhead removed, bit for bit.

The fluid fork-join solve integrates a 9-coordinate drift over ~65k windows (the
MMT fixed point runs iter_max windows on every pass), and at that size scipy's
BDF spends its time in wrappers rather than arithmetic: `lu_factor`/`lu_solve`
go through batching and finiteness checks, `norm` through `np.linalg.norm`, the
drift through `fun_wrapped`, and `change_D` rebuilds `compute_R(order, 1)` on
every step-size change although it depends on the order alone (BUG-100).

`LeanBDF` keeps scipy's own constructor, Jacobian handling, dense output and
step controller, and transcribes only `_step_impl` and `solve_bdf_system`
(scipy/integrate/_ivp/bdf.py) with those calls replaced by what they compute:

- the LU factorization and solve call LAPACK `getrf`/`getrs` directly, which is
  exactly what `lu_factor`/`lu_solve` do after their checks;
- ``norm(x)`` is ``sqrt(x.dot(x)) / sqrt(n)``, which is how `np.linalg.norm`
  evaluates a real vector before scipy divides by ``x.size ** 0.5``;
- ``compute_R(order, 1)`` is cached per order.

Every floating-point operation is the one scipy performs, in the same order, so
a trajectory is IDENTICAL to scipy's BDF, not merely close: on the fork-join
fixture the fluid metrics agree to 0.0 at 30 and 300 passes. A sparse Jacobian
keeps scipy's own step, since only the dense path was transcribed.

If scipy's BDF stops exposing the internals transcribed here, `available()` is
False and the caller keeps scipy's class.
"""

import math

import numpy as np
from scipy.integrate import BDF
from scipy.integrate._ivp import bdf as _bdf
from scipy.linalg import LinAlgWarning, get_lapack_funcs

_getrf, _getrs = get_lapack_funcs(('getrf', 'getrs'), (np.zeros((1, 1)),))

_NEWTON_MAXITER = getattr(_bdf, 'NEWTON_MAXITER', None)
_MIN_FACTOR = getattr(_bdf, 'MIN_FACTOR', None)
_MAX_FACTOR = getattr(_bdf, 'MAX_FACTOR', None)
_MAX_ORDER = getattr(_bdf, 'MAX_ORDER', None)
_compute_R = getattr(_bdf, 'compute_R', None)

_U_CACHE = {}


def available():
    """True when scipy's BDF still has the internals `LeanBDF` transcribes."""
    return (None not in (_NEWTON_MAXITER, _MIN_FACTOR, _MAX_FACTOR, _MAX_ORDER, _compute_R)
            and hasattr(BDF, '_step_impl'))


def resolve(method):
    """`LeanBDF` for the method name 'BDF', anything else unchanged.

    For the integrator argument of `solve_ivp` and of the stepping loops, so a
    caller that names scipy's BDF by string gets the same trajectory faster.
    """
    if isinstance(method, str) and method == 'BDF' and available():
        return LeanBDF
    return method


def _change_D(D, order, factor):
    """scipy's `change_D` with ``compute_R(order, 1)`` cached per order."""
    R = _compute_R(order, factor)
    U = _U_CACHE.get(order)
    if U is None:
        U = _U_CACHE[order] = _compute_R(order, 1)
    RU = R.dot(U)
    D[:order + 1] = np.dot(RU.T, D[:order + 1])


class LeanBDF(BDF):
    """scipy's BDF, same arithmetic, without the per-step wrappers."""

    def __init__(self, fun, t0, y0, t_bound, **kwargs):
        super().__init__(fun, t0, y0, t_bound, **kwargs)
        self._raw_fun = fun
        self._sqrt_n = self.n ** 0.5
        self._lean = not hasattr(self.J, 'tocsc') and self.y.dtype == np.float64
        if self._lean:
            def lu(A):
                self.nlu += 1
                lu_, piv, info = _getrf(A, overwrite_a=True)
                if info < 0:
                    raise ValueError('illegal value in %dth argument of internal getrf '
                                     '(lu_factor)' % -info)
                if info > 0:
                    import warnings
                    warnings.warn('Diagonal number %d is exactly zero. Singular matrix.'
                                  % info, LinAlgWarning, stacklevel=2)
                return lu_, piv
            self.lu = lu

    def _norm(self, x):
        return math.sqrt(x.dot(x)) / self._sqrt_n

    def _solve_bdf_system(self, t_new, y_predict, c, psi, LU, scale, tol):
        """scipy's `solve_bdf_system`."""
        fun = self._raw_fun
        lu_, piv = LU
        d = 0
        y = y_predict.copy()
        dy_norm_old = None
        converged = False
        for k in range(_NEWTON_MAXITER):
            self.nfev += 1
            f = np.asarray(fun(t_new, y), dtype=np.float64)
            if not np.all(np.isfinite(f)):
                break

            dy, info = _getrs(lu_, piv, c * f - psi - d, trans=0, overwrite_b=True)
            if info != 0:
                raise ValueError('illegal value in %dth argument of internal gesv|posv'
                                 % -info)
            dy_norm = self._norm(dy / scale)

            if dy_norm_old is None:
                rate = None
            else:
                rate = dy_norm / dy_norm_old

            if (rate is not None and (rate >= 1 or
                    rate ** (_NEWTON_MAXITER - k) / (1 - rate) * dy_norm > tol)):
                break

            y += dy
            d += dy

            if (dy_norm == 0 or
                    rate is not None and rate / (1 - rate) * dy_norm < tol):
                converged = True
                break

            dy_norm_old = dy_norm

        return converged, k + 1, y, d

    def _step_impl(self):
        if not self._lean:
            return super()._step_impl()
        t = self.t
        D = self.D

        max_step = self.max_step
        min_step = 10 * np.abs(np.nextafter(t, self.direction * np.inf) - t)
        if self.h_abs > max_step:
            h_abs = max_step
            _change_D(D, self.order, max_step / self.h_abs)
            self.n_equal_steps = 0
        elif self.h_abs < min_step:
            h_abs = min_step
            _change_D(D, self.order, min_step / self.h_abs)
            self.n_equal_steps = 0
        else:
            h_abs = self.h_abs

        atol = self.atol
        rtol = self.rtol
        order = self.order

        alpha = self.alpha
        gamma = self.gamma
        error_const = self.error_const

        J = self.J
        LU = self.LU
        current_jac = self.jac is None

        step_accepted = False
        while not step_accepted:
            if h_abs < min_step:
                return False, self.TOO_SMALL_STEP

            h = h_abs * self.direction
            t_new = t + h

            if self.direction * (t_new - self.t_bound) > 0:
                t_new = self.t_bound
                _change_D(D, order, np.abs(t_new - t) / h_abs)
                self.n_equal_steps = 0
                LU = None

            h = t_new - t
            h_abs = np.abs(h)

            y_predict = np.sum(D[:order + 1], axis=0)

            scale = atol + rtol * np.abs(y_predict)
            psi = np.dot(D[1: order + 1].T, gamma[1: order + 1]) / alpha[order]

            converged = False
            c = h / alpha[order]
            while not converged:
                if LU is None:
                    LU = self.lu(self.I - c * J)

                converged, n_iter, y_new, d = self._solve_bdf_system(
                    t_new, y_predict, c, psi, LU, scale, self.newton_tol)

                if not converged:
                    if current_jac:
                        break
                    J = self.jac(t_new, y_predict)
                    LU = None
                    current_jac = True

            if not converged:
                factor = 0.5
                h_abs *= factor
                _change_D(D, order, factor)
                self.n_equal_steps = 0
                LU = None
                continue

            safety = 0.9 * (2 * _NEWTON_MAXITER + 1) / (2 * _NEWTON_MAXITER
                                                        + n_iter)

            scale = atol + rtol * np.abs(y_new)
            error = error_const[order] * d
            error_norm = self._norm(error / scale)

            if error_norm > 1:
                factor = max(_MIN_FACTOR,
                             safety * error_norm ** (-1 / (order + 1)))
                h_abs *= factor
                _change_D(D, order, factor)
                self.n_equal_steps = 0
            else:
                step_accepted = True

        self.n_equal_steps += 1

        self.t = t_new
        self.y = y_new

        self.h_abs = h_abs
        self.J = J
        self.LU = LU

        D[order + 2] = d - D[order + 1]
        D[order + 1] = d
        for i in reversed(range(order + 1)):
            D[i] += D[i + 1]

        if self.n_equal_steps < order + 1:
            return True, None

        if order > 1:
            error_m = error_const[order - 1] * D[order]
            error_m_norm = self._norm(error_m / scale)
        else:
            error_m_norm = np.inf

        if order < _MAX_ORDER:
            error_p = error_const[order + 1] * D[order + 2]
            error_p_norm = self._norm(error_p / scale)
        else:
            error_p_norm = np.inf

        error_norms = np.array([error_m_norm, error_norm, error_p_norm])
        with np.errstate(divide='ignore'):
            factors = error_norms ** (-1 / np.arange(order, order + 3))

        delta_order = np.argmax(factors) - 1
        order += delta_order
        self.order = order

        factor = min(_MAX_FACTOR, safety * np.max(factors))
        self.h_abs *= factor
        _change_D(D, order, factor)
        self.n_equal_steps = 0
        self.LU = None

        return True, None

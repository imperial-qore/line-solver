"""
Exact expected tardiness in multiclass priority M/M/c queues.

Native Python ports of matlab/src/api/qsys/qsys_mmc_prio_tardiness.m and
qsys_mmc_prio_eta.m. Classes are given in priority order (class 1 highest),
all classes share one exponential service rate, FCFS within a class.

    qsys_mmc_prio_tardiness  stationary per-class E[(T_i - d_i)^+] and P(T_i > d_i)
    qsys_mmc_prio_eta        expected tardiness at arrival, conditional on the
                             state the arriving order observes

Reference:
    E. Hafizoglu, E.S. Gel, P. Keskinocak, Expected tardiness computations in
    multiclass priority M/M/c queues, INFORMS Journal on Computing 25(2):
    364-376, 2013.
"""

import math
import cmath

import numpy as np
from scipy.special import gammaln

from line_solver.api.io.logging import line_error
from line_solver.api.lti import laplace_invert

__all__ = ['qsys_mmc_prio_tardiness', 'qsys_mmc_prio_eta']


def _prio_type(type_, fname):
    t = str(type_).lower()
    if t in ('np', 'hol', 'nonpreemptive', 'non-preemptive'):
        return False
    if t in ('pr', 'prpr', 'preemptive', 'fcfsprprio'):
        return True
    line_error(fname, "unknown priority type '%s', use 'np' or 'pr'" % type_,
               'LINE:input:Argument')


def _is_pos_int(x):
    return np.isscalar(x) and float(x) >= 1 and float(x) == math.floor(float(x))


def _erlangc(c, A):
    B = 1.0
    for k in range(1, c + 1):
        B = A * B / (k + A * B)
    return c * B / (c - A * (1 - B))


def _busy_lst(s, lb, cmu):
    """LST of the M/M/1 busy period (rates lb, cmu), conjugate form."""
    a = lb + cmu
    b = 2.0 * math.sqrt(lb * cmu)
    return 2.0 * cmu / (s + a + cmath.sqrt(s + a - b) * cmath.sqrt(s + a + b))


def _pr_state_lst(s, lb, mu, c):
    """Theorem 4: transforms f_0..f_{c-1} of an order starting with v ahead."""
    M = np.zeros((c, c), dtype=complex)
    for v in range(c):
        M[v, v] = s + lb + (v + 1) * mu
        if v < c - 1:
            M[v, v + 1] = -lb
        if v > 0:
            M[v, v - 1] = -v * mu
    M[c - 1, c - 1] = s + lb + c * mu - lb * _busy_lst(s, lb, c * mu)
    return np.linalg.solve(M, mu * np.ones(c, dtype=complex))


def _pr_means(lb, mu, c):
    M = np.zeros((c, c))
    for v in range(c):
        M[v, v] = lb + (v + 1) * mu
        if v < c - 1:
            M[v, v + 1] = -lb
        if v > 0:
            M[v, v - 1] = -v * mu
    rhs = np.ones(c)
    M[c - 1, c - 1] = c * mu
    rhs[c - 1] = 1 + lb / (c * mu - lb)
    return np.linalg.solve(M, rhs)


def _exp_mix_tard(mu, theta, Pc, d):
    """T = X + B*Y, X ~ Exp(mu), Y ~ Exp(theta), B ~ Bernoulli(Pc)."""
    S = 1.0 / mu + Pc / theta
    if d <= 0:
        return S, S - d, 1.0
    if math.isinf(d):
        return S, 0.0, 0.0
    delta = theta - mu
    E1 = d if delta == 0 else -math.expm1(-delta * d) / delta
    emd = math.exp(-mu * d)
    T = (1 - Pc) * emd / mu + Pc * (emd / mu + emd * (1 + mu * E1) / theta)
    P = (1 - Pc) * emd + Pc * emd * (1 + mu * E1)
    return S, T, P


def _invert_tard(F, S, d, method):
    if d <= 0:
        return S - d, 1.0
    if math.isinf(d):
        return 0.0, 0.0
    T = laplace_invert(lambda s: (s * S - 1 + F(s)) / s ** 2, d, method)
    P = laplace_invert(lambda s: (1 - F(s)) / s, d, method)
    return min(max(float(np.real(T)), 0.0), S), min(max(float(np.real(P)), 0.0), 1.0)


def _hypo_tard(K, mu, theta, d, S):
    """T = Exp(mu) + Erlang(K, theta) by nonnegative Poisson series."""
    if d <= 0:
        return S - d, 1.0
    if math.isinf(d):
        return 0.0, 0.0
    w = 1.0 - mu / theta
    M = 0 if w <= 0 else int(math.ceil(math.log(1e-18) / math.log(w)))
    y = theta * d
    j = np.arange(K + M + 2, dtype=float)
    p = np.exp(-y + j * math.log(y) - gammaln(j + 1))
    Qc = np.concatenate([[0.0], np.cumsum(p)])
    m = np.arange(M + 1)
    wm = w ** m
    P = Qc[K] + float(np.sum(wm * p[K + m]))
    T = (float(np.sum((K - np.arange(K)) * p[:K])) + float(np.sum(wm * Qc[K + m + 1]))) / theta
    return min(max(T, 0.0), S), min(max(P, 0.0), 1.0)


def qsys_mmc_prio_tardiness(lambda_val, mu, c, d, type='np', method='euler'):
    """Stationary expected tardiness in a priority M/M/c queue.

    Returns (Tard, Ptard, res): per-class E[(T_i - d_i)^+], P(T_i > d_i) and a
    dict with meanSojournTime, tardiness, probTardy, dueDate, type, method,
    analyzer. ``lambda_val`` lists the per-class rates in priority order
    (class 1 highest), ``mu`` the common service rate, ``d`` a scalar or one
    due date per class (inf = none), ``type`` 'np' (HOL) or 'pr' (preemptive
    resume) and ``method`` the Laplace inversion method of laplace_invert.

    Reference: Hafizoglu, Gel, Keskinocak, INFORMS J. Comput. 25(2), 2013.
    """
    fname = 'qsys_mmc_prio_tardiness'
    lam = np.asarray(lambda_val, dtype=float).reshape(-1)
    R = lam.size
    if R == 0 or np.any(lam <= 0) or not np.isscalar(mu) or mu <= 0:
        line_error(fname, 'lambda must be positive and mu a positive scalar', 'LINE:input:Argument')
    if not _is_pos_int(c):
        line_error(fname, 'c must be a positive integer', 'LINE:input:Argument')
    mu = float(mu); c = int(c)
    dv = np.asarray(d, dtype=float).reshape(-1)
    if dv.size == 1:
        dv = np.repeat(dv, R)
    if dv.size != R or np.any(np.isnan(dv)):
        line_error(fname, 'd must be a scalar or one due date per class', 'LINE:input:Argument')
    preemptive = _prio_type(type, fname)
    Lam = np.cumsum(lam)
    A = Lam[-1] / mu
    if A >= c:
        line_error(fname, 'unstable system: lambda/(c mu) = %g >= 1' % (A / c), 'LINE:input:Unstable')
    Tard = np.zeros(R); Ptard = np.zeros(R); S = np.zeros(R)
    PcAll = _erlangc(c, A)
    for i in range(R):
        lb = 0.0 if i == 0 else float(Lam[i] - lam[i])
        Li = float(Lam[i])
        if preemptive:
            a = Li / mu
            rho = Li / (c * mu)
            pv = np.zeros(c + 1)
            pv[0] = 1.0
            for v in range(1, c + 1):
                pv[v] = pv[v - 1] * a / v
            pv = pv / (np.sum(pv[:c]) + pv[c] / (1 - rho))
            if lb == 0:
                S[i], Tard[i], Ptard[i] = _exp_mix_tard(mu, c * mu - Li, pv[c] / (1 - rho), dv[i])
                continue
            Sv = _pr_means(lb, mu, c)
            S[i] = float(pv[:c] @ Sv) + pv[c] / (1 - rho) * Sv[c - 1] \
                + pv[c] / ((c * mu - lb) * (1 - rho) ** 2)

            def F(s, lb=lb, rho=rho, pv=pv):
                f = _pr_state_lst(s, lb, mu, c)
                g = _busy_lst(s, lb, c * mu)
                return complex(pv[:c] @ f) + pv[c] * g * f[c - 1] / (1 - rho * g)
        else:
            sig = Li / (c * mu)
            if lb == 0:
                S[i], Tard[i], Ptard[i] = _exp_mix_tard(mu, c * mu - Li, PcAll, dv[i])
                continue
            S[i] = 1 / mu + PcAll / ((1 - sig) * (c * mu - lb))

            def F(s, lb=lb, sig=sig):
                g = _busy_lst(s, lb, c * mu)
                return mu / (s + mu) * (1 - PcAll + PcAll * (1 - sig) * g / (1 - sig * g))
        Tard[i], Ptard[i] = _invert_tard(F, S[i], dv[i], method)
    tstr = 'pr' if preemptive else 'np'
    res = {'meanSojournTime': S, 'tardiness': Tard, 'probTardy': Ptard, 'dueDate': dv,
           'type': tstr, 'method': method,
           'analyzer': 'exact:M/M/%d-prio-%s-tardiness' % (c, tstr)}
    return Tard, Ptard, res


def qsys_mmc_prio_eta(lambda_val, mu, c, r, v, q=0, d=0.0, type='np', method='euler'):
    """Expected tardiness at arrival (ETA) in a priority M/M/c queue.

    Returns (Tard, Ptard, S): E[(T - d)^+], P(T > d) and E[T] of a class-r
    order (1-based, class 1 highest) given what it observes on arrival. For
    type 'np', ``v`` is the total number of orders in the system and ``q`` the
    number of class <= r orders waiting (used when v >= c); for type 'pr',
    ``v`` is the number of class <= r orders in the system and ``q`` is
    ignored. ``d`` may be a scalar or an array; the outputs have its shape.

    Reference: Hafizoglu, Gel, Keskinocak, INFORMS J. Comput. 25(2), 2013.
    """
    fname = 'qsys_mmc_prio_eta'
    lam = np.asarray(lambda_val, dtype=float).reshape(-1)
    if lam.size == 0 or np.any(lam < 0) or not np.isscalar(mu) or mu <= 0:
        line_error(fname, 'lambda must be nonnegative and mu a positive scalar', 'LINE:input:Argument')
    if not _is_pos_int(c):
        line_error(fname, 'c must be a positive integer', 'LINE:input:Argument')
    if not _is_pos_int(r) or int(r) > lam.size:
        line_error(fname, 'r must be a class index of lambda', 'LINE:input:Argument')
    for x in (v, q):
        if not np.isscalar(x) or float(x) < 0 or float(x) != math.floor(float(x)):
            line_error(fname, 'v and q must be nonnegative integers', 'LINE:input:Argument')
    darr = np.asarray(d, dtype=float)
    if np.any(np.isnan(darr)):
        line_error(fname, 'd must not be NaN', 'LINE:input:Argument')
    preemptive = _prio_type(type, fname)
    mu = float(mu); c = int(c); r = int(r); v = int(v); q = int(q)
    lb = float(np.sum(lam[:r - 1]))
    if lb >= c * mu:
        line_error(fname, 'higher-priority load %g >= 1' % (lb / (c * mu)), 'LINE:input:Unstable')
    if preemptive:
        K = max(v - c + 1, 0)
    else:
        K = 0 if v <= c - 1 else q + 1
    flat = darr.reshape(-1)
    Tard = np.zeros(flat.size); Ptard = np.zeros(flat.size)
    if lb == 0 or (K == 0 and not preemptive):
        S = 1 / mu + K / (c * mu - lb)
        for n, dn in enumerate(flat):
            Tard[n], Ptard[n] = _hypo_tard(K, mu, c * mu, float(dn), S)
    else:
        if preemptive:
            Sv = _pr_means(lb, mu, c)
            if v <= c - 1:
                S = float(Sv[v])

                def F(s):
                    return complex(_pr_state_lst(s, lb, mu, c)[v])
            else:
                S = float(Sv[c - 1]) + K / (c * mu - lb)

                def F(s):
                    return complex(_pr_state_lst(s, lb, mu, c)[c - 1]) * _busy_lst(s, lb, c * mu) ** K
        else:
            S = 1 / mu + K / (c * mu - lb)

            def F(s):
                return mu / (s + mu) * _busy_lst(s, lb, c * mu) ** K
        for n, dn in enumerate(flat):
            Tard[n], Ptard[n] = _invert_tard(F, S, float(dn), method)
    if darr.ndim == 0:
        return float(Tard[0]), float(Ptard[0]), float(S)
    return Tard.reshape(darr.shape), Ptard.reshape(darr.shape), float(S)

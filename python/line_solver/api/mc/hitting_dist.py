"""
Distribution of the hitting time of a rarely visited set by regenerative
simulation of a continuous-time Markov chain.

Glynn, Nakayama and Tuffin, "Comparing regenerative-simulation-based
estimators of the distribution of the hitting time to a rarely visited set",
Proc. Winter Simulation Conference 2020, 421-432. Five estimators of
F(t) = P(T <= t): exponential (eq. 6), convolution (eq. 10), corrected
convolution (Estimator 3), gamma (Estimator 4) and bootstrap (Estimator 5),
all built on measure-specific importance sampling of regenerative cycles.

Port of matlab/src/api/mc/ctmc_hitting_dist.m. All draws come from one
MRG32k3a stream seeded by the affine map of sim_prio_tailquantile and consumed
in the MATLAB order (crude cycles, importance cycles, bootstrap; holding time
before successor), so a seed reproduces the MATLAB estimates up to the last
ulps of log() and of the summation order. State indices of a generator are
0-based here and 1-based in MATLAB.
"""

from math import exp, floor, log, sqrt
from typing import Any, Callable, Dict, Optional, Sequence, Tuple, Union

import numpy as np
from scipy.special import gammainc

from line_solver.api.io.errors import LineInputError, LineNumericalError
from line_solver.api.sim.dist import norminv
from line_solver.api.sim.prio_tailquantile import _Mrg32k3a

__all__ = ['ctmc_hitting_dist']

_CALLER = 'ctmc_hitting_dist'
_METHODS = ('exp', 'conv', 'corr', 'gamma', 'boot')


def _input(msg: str, kind: str = 'Argument') -> LineInputError:
    return LineInputError('%s: %s' % (_CALLER, msg), error_id='LINE:input:%s' % kind)


def _numerical(msg: str, kind: str) -> LineNumericalError:
    return LineNumericalError('%s: %s' % (_CALLER, msg), error_id='LINE:numerical:%s' % kind)


def _pick(w: Sequence[float], u: float) -> int:
    """Index drawn from the weights W by the uniform U, by a left-to-right scan."""
    target = u * float(np.sum(w))
    acc = 0.0
    j = -1
    for k in range(len(w)):
        if w[k] > 0:
            acc += w[k]
            j = k
            if target < acc:
                return j
    return j


def _var(x: np.ndarray) -> float:
    n = x.size
    m = float(np.sum(x)) / n
    return float(np.sum((x - m) ** 2)) / (n - 1)


def ctmc_hitting_dist(trans: Union[Callable, np.ndarray], x0: Any, target: Any,
                      t: Sequence[float], method: str = 'conv', nsamples: int = 10000,
                      gamma: float = 0.5, istrans: Union[None, Callable, np.ndarray] = None,
                      nboot: Optional[int] = None, maxbootdraws: float = 1e8,
                      maxsteps: float = 1e7, q: Optional[Sequence[float]] = None,
                      conflevel: float = 0.95, seed: int = 23000) -> Tuple[np.ndarray, Dict[str, Any]]:
    """
    Distribution of the hitting time of a rarely visited set of a CTMC.

    The chain starts in the regeneration state ``x0`` and a cycle ends at its
    first return to ``x0``. ``nsamples*gamma`` cycles of crude simulation
    estimate the cycle statistics under the original law; the remaining cycles
    run under the change of measure ``istrans`` (acting on the embedded jump
    chain, holding times drawn from the original rates) and estimate
    p = P(T < tau) and the law of the time V to reach the set inside a cycle.

    Args:
        trans: callable ``(Y, rates) = trans(x)`` returning, for a 1-D state x,
            the successor states (one per row) and their rates (rows equal to x
            and zero rates are ignored), or a square generator matrix Q, in
            which case a state is its 0-based row index.
        x0: regeneration state (1-D array, or a row index of Q); not in the set.
        target: callable ``target(x) -> bool``, or with a matrix Q a sequence of
            0-based row indices or a boolean mask over the rows.
        t: times at which the distribution is evaluated.
        method: 'exp', 'conv' (default), 'corr', 'gamma' or 'boot', the
            estimate returned as F. The info dict carries all four analytic ones.
        nsamples: total number of cycles n (default 10000).
        gamma: fraction of the cycles run by crude simulation (default 0.5).
        istrans: change of measure, a callable ``rates' = istrans(x, Y, rates)``
            over the successors ``trans`` gave, or with a matrix Q an importance
            generator of the same size. A transition with a positive rate must
            keep a positive importance rate. None: no importance sampling.
        nboot: bootstrap replications (default nsamples).
        maxbootdraws: cap on the expected cycle draws of the bootstrap.
        maxsteps: jumps allowed in one cycle.
        q: quantile levels for the exponential quantile and conditional tail
            expectation of eq. (7).
        conflevel: level of the intervals.
        seed: nonnegative integer below 2^31.

    Returns:
        (F, info): F is the estimate of P(T <= t) at each t; info carries mu,
        muci, p, zeta, eta, theta, r, shape, rate, nCS, nIS, hitsCS, hitsIS,
        Fexp, Fconv, Fcorr, Fgamma, Fboot (method 'boot' only, else None) and,
        when q is set, q, quantile, quantileci, cte, cteci. NaN marks an
        estimator the sample cannot define (corr without a crude cycle that
        returned before the set, gamma without a positive variance estimate).
    """
    method = str(method).lower()
    if method not in _METHODS:
        raise _input('method must be one of exp, conv, corr, gamma, boot.', 'Option')

    def is_int(v) -> bool:
        return np.isscalar(v) and np.isfinite(v) and float(v) == floor(float(v))

    if not is_int(nsamples) or nsamples < 4:
        raise _input('nsamples must be an integer >= 4.', 'Option')
    nsamples = int(nsamples)
    if not np.isscalar(gamma) or not (0.0 < gamma < 1.0):
        raise _input('gamma must lie in (0,1).', 'Option')
    nCS = int(floor(gamma * nsamples + 0.5))
    nIS = nsamples - nCS
    if nCS < 2 or nIS < 2:
        raise _input('gamma leaves fewer than 2 cycles to crude or importance sampling.', 'Option')
    if nboot is None:
        nboot = nsamples
    if not is_int(nboot) or nboot < 1:
        raise _input('nboot must be a positive integer.', 'Option')
    nboot = int(nboot)
    if not (maxsteps >= 1):
        raise _input('maxsteps must be a positive number.', 'Option')
    if not (maxbootdraws >= 1):
        raise _input('maxbootdraws must be a positive number.', 'Option')
    if not (0.0 < conflevel < 1.0):
        raise _input('conflevel must lie in (0,1).', 'Option')
    if not is_int(seed) or seed < 0 or seed >= 2 ** 31:
        raise _input('seed must be an integer in [0, 2^31).', 'Option')
    qlev = np.asarray([] if q is None else q, dtype=float).ravel()
    if np.any(~((qlev > 0) & (qlev < 1))):
        raise _input('q must lie in (0,1).', 'Option')
    t = np.asarray(t, dtype=float).ravel()
    if t.size == 0 or np.any(~np.isfinite(t)) or np.any(t < 0):
        raise _input('t must be a non-empty vector of finite nonnegative times.')

    # successor and target functions
    matrix_mode = not callable(trans)
    if matrix_mode:
        Q = np.asarray(trans, dtype=float)
        if Q.ndim != 2 or Q.shape[0] != Q.shape[1] or Q.shape[0] < 2:
            raise _input('a generator trans must be a square matrix of order >= 2.')
        n = Q.shape[0]
        if not is_int(x0) or x0 < 0 or x0 >= n:
            raise _input('x0 must be a row index of the generator.')
        x0 = int(x0)
        if callable(target):
            isA = np.array([bool(target(i)) for i in range(n)])
        else:
            tg = np.asarray(target)
            if tg.dtype == bool:
                if tg.size != n:
                    raise _input('a boolean target must have one entry per state.')
                isA = tg.ravel().copy()
            else:
                tv = tg.ravel()
                if tv.size == 0 or np.any(tv < 0) or np.any(tv >= n) or np.any(tv != np.round(tv)):
                    raise _input('target must be a non-empty set of row indices of the generator.')
                isA = np.zeros(n, dtype=bool)
                isA[tv.astype(int)] = True
        succ = []
        srate = []
        for i in range(n):
            row = Q[i, :].copy()
            row[i] = 0.0
            if np.any(row < 0) or np.any(~np.isfinite(row)):
                raise _input('the off-diagonal rates of the generator must be finite and nonnegative.')
            idx = np.nonzero(row > 0)[0]
            succ.append(idx)
            srate.append(row[idx])

        def stepfun(x):
            return succ[x], srate[x]

        def targetfun(x):
            return bool(isA[x])

        if istrans is not None:
            Qis = np.asarray(istrans, dtype=float)
            if Qis.shape != (n, n):
                raise _input('with a generator trans, istrans must be a generator of the same size.', 'Option')

            def isrfun(x, Y, r):
                return Qis[x, Y]
        else:
            isrfun = None
    else:
        if not callable(target):
            raise _input('with a function trans, target must be callable.')
        x0 = np.asarray(x0, dtype=float).ravel()
        if x0.size == 0:
            raise _input('x0 must be a non-empty state.')

        def stepfun(x):
            Y, rt = trans(x)
            Y = np.atleast_2d(np.asarray(Y, dtype=float))
            rt = np.asarray(rt, dtype=float).ravel()
            if Y.shape[0] != rt.size:
                raise _input('trans must return one rate per successor row.')
            if np.any(~np.isfinite(rt)) or np.any(rt < 0):
                raise _input('trans must return finite nonnegative rates.')
            keep = rt > 0
            for j in range(rt.size):
                if keep[j] and np.array_equal(Y[j, :], x):
                    keep[j] = False
            return Y[keep, :], rt[keep]

        def targetfun(x):
            return bool(target(x))

        if istrans is not None:
            if not callable(istrans):
                raise _input('with a function trans, istrans must be callable.', 'Option')
            isrfun = istrans
        else:
            isrfun = None
    if targetfun(x0):
        raise _input('the regeneration state x0 lies in the target set.')

    rng = _Mrg32k3a(int(seed))

    def cycle(use_is: bool):
        x = x0
        a = 0.0
        L = 1.0
        nsteps = 0
        while True:
            Y, rt = stepfun(x)
            qx = float(np.sum(rt))
            if not (qx > 0):
                raise _input('the chain reached an absorbing state outside the target set, so the cycle never ends.')
            a -= log(rng.next()) / qx
            if not use_is:
                j = _pick(rt, rng.next())
            else:
                ri = np.asarray(isrfun(x, Y, rt), dtype=float).ravel()
                if ri.size != rt.size or np.any(~np.isfinite(ri)) or np.any(ri < 0):
                    raise _input('istrans must return one finite nonnegative rate per successor.', 'Option')
                if np.any((rt > 0) & (ri <= 0)):
                    raise _input('the change of measure gives zero rate to a transition the chain can take.', 'Option')
                qi = float(np.sum(ri))
                j = _pick(ri, rng.next())
                L *= (rt[j] / qx) / (ri[j] / qi)
            x = int(Y[j]) if matrix_mode else Y[j, :]
            if targetfun(x):
                return a, True, L
            if (x == x0) if matrix_mode else np.array_equal(x, x0):
                return a, False, L
            nsteps += 1
            if nsteps >= maxsteps:
                raise _numerical('a cycle took more than maxsteps = %g jumps.' % maxsteps, 'MaxIter')

    aCS = np.zeros(nCS)
    hitCS = np.zeros(nCS, dtype=bool)
    for i in range(nCS):
        aCS[i], hitCS[i], _ = cycle(False)
    aIS = np.zeros(nIS)
    hitIS = np.zeros(nIS, dtype=bool)
    LIS = np.ones(nIS)
    for i in range(nIS):
        aIS[i], hitIS[i], LIS[i] = cycle(isrfun is not None)

    # moment estimators
    wIS = LIS * hitIS
    p = float(np.sum(wIS)) / nIS
    if not (p > 0):
        raise _numerical('no importance-sampled cycle reached the target set; increase nsamples '
                         'or supply istrans.', 'NoSample')
    zeta = float(np.sum(aCS)) / nCS
    mu = zeta / p
    ret = ~hitCS
    s1 = float(np.sum(aCS * ret)) / nCS
    s2 = float(np.sum(aCS ** 2 * ret)) / nCS
    s3 = float(np.sum(aCS ** 3 * ret)) / nCS
    eta = s1 / p

    z = norminv(1.0 - (1.0 - conflevel) / 2.0)
    semu = sqrt(_var(aCS) / nCS / p ** 2 + zeta ** 2 * (_var(wIS) / nIS) / p ** 4)
    muci = np.array([mu - z * semu, mu + z * semu])

    vidx = np.nonzero(hitIS)[0]
    vval = aIS[vidx]
    vw = wIS[vidx] / float(np.sum(wIS[vidx]))

    nt = t.size
    Fexp = 1.0 - np.exp(-t / mu)

    Fconv = np.zeros(nt)
    for k in range(nt):
        x = t[k] - vval
        inn = x >= 0
        if eta > 0:
            g = 1.0 - np.exp(-x[inn] / eta)
        else:
            g = np.ones(int(np.count_nonzero(inn)))
        Fconv[k] = float(np.sum(vw[inn] * g))

    theta = float('nan')
    r = float('nan')
    Fcorr = np.full(nt, np.nan)
    if p < 1 and s1 > 0:
        m1 = s1 / (1 - p)
        m2 = s2 / (1 - p)
        m3 = s3 / (1 - p)
        chi1 = 1.0 / m1
        chi2 = (2 * m1 ** 2 - m2) / (2 * m1 ** 3)
        chi3 = (3 * m2 ** 2 - 6 * m2 * m1 ** 2 + 6 * m1 ** 4 - m1 * m3) / (6 * m1 ** 5)
        del1 = (2 * m1 ** 2 - m2) / (2 * m1 ** 2)
        del2 = (12 * m1 ** 4 - 12 * m2 * m1 ** 2 + 15 * m2 ** 2 - 8 * m3 * m1) / (24 * m1 ** 4)
        theta = chi1 * p + chi2 * p ** 2 + chi3 * p ** 3
        r = del1 * p + del2 * p ** 2
        for k in range(nt):
            x = t[k] - vval
            inn = x >= 0
            g = 1.0 - (1.0 - p) * np.exp(-theta * x[inn] + r)
            Fcorr[k] = float(np.sum(vw[inn] * g))

    ET2 = (float(np.sum(aCS ** 2)) / nCS + 2 * s1 * mu) / p
    sigma2 = ET2 - mu ** 2
    if sigma2 > 0:
        shape = mu ** 2 / sigma2
        rate = mu / sigma2
        Fgamma = gammainc(shape, rate * t)
    else:
        shape = float('nan')
        rate = float('nan')
        Fgamma = np.full(nt, np.nan)

    Fboot = None
    if method == 'boot':
        if p >= 1:
            raise _numerical('the estimate of p is %g >= 1, so the geometric number of cycles of the '
                             'bootstrap is undefined.' % p, 'Infeasible')
        if nboot * (1 - p) / p > maxbootdraws:
            raise _input('the bootstrap would draw about %g cycles (p = %g); use another method or raise '
                         'maxbootdraws.' % (nboot * (1 - p) / p, p), 'Option')
        kval = aCS[ret]
        nK = kval.size
        if nK == 0:
            raise _numerical('no crude cycle returned before reaching the target set, so the bootstrap '
                             'has no cycle length to resample.', 'NoSample')
        lq = log(1 - p)
        Tb = np.zeros(nboot)
        for l in range(nboot):
            M = int(floor(log(rng.next()) / lq))
            S = 0.0
            for _ in range(M):
                S += kval[int(floor(rng.next() * nK))]
            Tb[l] = S + vval[_pick(vw, rng.next())]
        Fboot = np.array([float(np.sum(Tb <= tk)) / nboot for tk in t])

    F = {'exp': Fexp, 'conv': Fconv, 'corr': Fcorr, 'gamma': Fgamma, 'boot': Fboot}[method]
    info: Dict[str, Any] = {
        'method': method, 'mu': mu, 'muci': muci, 'p': p, 'zeta': zeta, 'eta': eta,
        'theta': theta, 'r': r, 'shape': shape, 'rate': rate, 'nCS': nCS, 'nIS': nIS,
        'hitsCS': int(np.count_nonzero(hitCS)), 'hitsIS': int(np.count_nonzero(hitIS)),
        'Fexp': Fexp, 'Fconv': Fconv, 'Fcorr': Fcorr, 'Fgamma': Fgamma, 'Fboot': Fboot,
    }
    if qlev.size > 0:
        c = -np.log(1 - qlev)
        info['q'] = qlev
        info['quantile'] = c * mu
        info['quantileci'] = np.outer(c, muci)
        info['cte'] = (1 + c) * mu
        info['cteci'] = np.outer(1 + c, muci)
    return F, info

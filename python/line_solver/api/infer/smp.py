"""
Estimation of semi-Markov multi-state models from right-censored sojourn data.

Native Python twin of matlab/src/api/infer/infer_smp.m, infer_smp_family.m,
infer_smp_env.m, infer_smp_hazard.m and infer_smp_nelson_aalen.m. The maximizer
is the same deterministic Nelder-Mead in all four codebases, so the four fits
agree to the optimizer tolerance.

DATA CODING, the same in every codebase so one data file serves all four: one
row per observed sojourn, the process entered state ``from_[k]`` (1..E), stayed
``dur[k] > 0``, then moved to state ``to[k]`` (1..E), or ``to[k] = 0`` when it
was still in ``from_[k]`` when observation stopped (right censoring). The states
of a fit (its ``arcs`` from/to) are 1-based for the same reason;
``infer_smp_env`` maps state e to environment stage e-1.

Reference: A. Asanjarani, B. Liquet, Y. Nazarathy, Estimation of semi-Markov
multi-state models: a comparison of the sojourn times and transition
intensities approaches, arXiv:2005.14462 (2020).
"""

from typing import Any, Dict, List, Optional, Sequence

import numpy as np
from scipy.special import erfc, gammaincc, gammaln

from line_solver.api.io.errors import make_line_error

__all__ = ['infer_smp', 'infer_smp_family', 'infer_smp_env', 'infer_smp_hazard', 'infer_smp_nelson_aalen']

_FAMILIES = ('exp', 'weibull', 'gamma', 'lognormal')


def _err(msg, ident='LINE:input:Argument'):
    return make_line_error(msg, ident)


# --------------------------------------------------------------------------------------------------------------------
# families
# --------------------------------------------------------------------------------------------------------------------

def infer_smp_family(family: str, mode: str, *args):
    """The parametric families infer_smp fits, in unconstrained coordinates THETA (MATLAB infer_smp_family):

      'exp'        THETA = log(rate)                    Exp(rate)
      'weibull'    THETA = [log(shape), log(scale)]     Weibull(shape, scale)
      'gamma'      THETA = [log(shape), log(scale)]     Gamma(shape, scale)
      'lognormal'  THETA = [mu, log(sigma)]             Lognormal(mu, sigma)

    Modes: 'npar' -> number of parameters; 'logfs', theta, t, eta -> (log f, log S) at t under the
    proportional-hazards factor exp(eta) (H = H0 exp(eta), log f = log h0 + eta - H; the gamma and lognormal
    survival is floored at 1e-300 before the log); 'natural', theta -> natural parameters; 'theta0', tev, texp ->
    starting point from the event times and the total exposure; 'dist', theta, eta -> the LINE distribution of the
    law with hazard h0(t) exp(eta), refused for gamma and lognormal when eta != 0.
    """
    family = str(family).lower()
    if mode == 'npar':
        if family == 'exp':
            return 1
        if family in ('weibull', 'gamma', 'lognormal'):
            return 2
        raise _err("Unknown family '%s': use 'exp', 'weibull', 'gamma' or 'lognormal'." % family)
    if mode == 'logfs':
        return _logfs(family, *args)
    if mode == 'natural':
        th = np.asarray(args[0], dtype=float).ravel()
        if family == 'exp':
            return np.array([np.exp(th[0])])
        if family in ('weibull', 'gamma'):
            return np.array([np.exp(th[0]), np.exp(th[1])])
        return np.array([th[0], np.exp(th[1])])
    if mode == 'theta0':
        tev = np.asarray(args[0], dtype=float).ravel()
        texp = float(args[1])
        d = tev.size
        if family == 'exp':
            return np.array([np.log(d / texp)])
        if family in ('weibull', 'gamma'):
            return np.array([0.0, np.log(texp / d)])
        lt = np.log(tev)
        sg = 1.0
        if d >= 2 and np.std(lt, ddof=1) > 0:
            sg = float(np.std(lt, ddof=1))
        return np.array([float(np.mean(lt)), np.log(sg)])
    if mode == 'dist':
        from line_solver.distributions import Exp, Weibull, Gamma, Lognormal
        th = args[0]
        eta = float(args[1])
        p = infer_smp_family(family, 'natural', th)
        if family == 'exp':
            return Exp(p[0] * np.exp(eta))
        if family == 'weibull':
            return Weibull(p[0], p[1] * np.exp(-eta / p[0]))
        if eta != 0:
            raise _err("A '%s' law scaled by a proportional-hazards factor is not a '%s' law, so it has no LINE "
                       "distribution: build the environment at the baseline (z = 0), or fit 'exp' or 'weibull'."
                       % (family, family), 'LINE:unsupported:Distribution')
        if family == 'gamma':
            return Gamma(p[0], p[1])
        return Lognormal(p[0], p[1])
    raise _err("Unknown mode '%s'." % mode)


def _logfs(family, th, t, eta=None):
    th = np.asarray(th, dtype=float).ravel()
    t = np.asarray(t, dtype=float).ravel()
    eta = 0.0 if eta is None else np.asarray(eta, dtype=float).ravel()
    if family == 'exp':
        lam = np.exp(th[0])
        logh0 = np.log(lam) * np.ones(t.shape)
        H0 = lam * t
    elif family == 'weibull':
        k = np.exp(th[0])
        s = np.exp(th[1])
        H0 = (t / s) ** k
        logh0 = np.log(k) - np.log(s) + (k - 1) * (np.log(t) - np.log(s))
    elif family == 'gamma':
        a = np.exp(th[0])
        b = np.exp(th[1])
        lf0 = (a - 1) * np.log(t) - t / b - gammaln(a) - a * np.log(b)
        lS0 = np.log(np.maximum(gammaincc(a, t / b), 1e-300))
        H0 = -lS0
        logh0 = lf0 - lS0
    else:
        mu = th[0]
        sg = np.exp(th[1])
        z = (np.log(t) - mu) / sg
        lf0 = -np.log(t) - np.log(sg) - 0.5 * np.log(2 * np.pi) - z ** 2 / 2
        lS0 = np.log(np.maximum(0.5 * erfc(z / np.sqrt(2)), 1e-300))
        H0 = -lS0
        logh0 = lf0 - lS0
    H = H0 * np.exp(eta)
    logS = -H
    logf = logh0 + eta - H
    return logf, logS


# --------------------------------------------------------------------------------------------------------------------
# optimizer
# --------------------------------------------------------------------------------------------------------------------

def _nelder_mead(f, x0, tolx, tolf, maxit):
    """Deterministic Nelder-Mead (Lagarias et al. 1998, the fminsearch variant), restarted from its own optimum
    while a restart improves by more than tolf."""
    n = np.asarray(x0).size
    if maxit is None:
        maxit = 2000 * n
    x = np.asarray(x0, dtype=float).ravel().copy()
    fx = f(x)
    for _ in range(4):
        xn, fn = _nm_run(f, x, tolx, tolf, maxit)
        improved = fx - fn > tolf
        if fn <= fx:
            x, fx = xn, fn
        if not improved:
            break
    return x


def _nm_run(f, x0, tolx, tolf, maxit):
    n = x0.size
    v = np.zeros((n, n + 1))
    fv = np.zeros(n + 1)
    v[:, 0] = x0
    fv[0] = f(x0)
    for j in range(n):
        y = x0.copy()
        if y[j] != 0:
            y[j] = 1.05 * y[j]
        else:
            y[j] = 0.00025
        v[:, j + 1] = y
        fv[j + 1] = f(y)
    ix = np.argsort(fv, kind='stable')
    fv = fv[ix]
    v = v[:, ix]
    it = 0
    while it < maxit:
        if np.max(np.abs(fv[0] - fv[1:])) <= tolf and np.max(np.abs(v[:, 1:] - v[:, [0]])) <= tolx:
            break
        xbar = np.sum(v[:, :n], axis=1) / n
        xr = 2 * xbar - v[:, -1]
        fr = f(xr)
        if fr < fv[0]:
            xe = 3 * xbar - 2 * v[:, -1]
            fe = f(xe)
            if fe < fr:
                v[:, -1] = xe
                fv[-1] = fe
            else:
                v[:, -1] = xr
                fv[-1] = fr
        elif fr < fv[n - 1]:
            v[:, -1] = xr
            fv[-1] = fr
        else:
            shrink = False
            if fr < fv[-1]:
                xc = 1.5 * xbar - 0.5 * v[:, -1]
                fc = f(xc)
                if fc <= fr:
                    v[:, -1] = xc
                    fv[-1] = fc
                else:
                    shrink = True
            else:
                xcc = 0.5 * xbar + 0.5 * v[:, -1]
                fcc = f(xcc)
                if fcc < fv[-1]:
                    v[:, -1] = xcc
                    fv[-1] = fcc
                else:
                    shrink = True
            if shrink:
                for j in range(1, n + 1):
                    v[:, j] = v[:, 0] + 0.5 * (v[:, j] - v[:, 0])
                    fv[j] = f(v[:, j])
        ix = np.argsort(fv, kind='stable')
        fv = fv[ix]
        v = v[:, ix]
        it += 1
    return v[:, 0].copy(), float(fv[0])


def _hessian_se(f, x):
    """Standard errors from the central-difference Hessian of the negative log-likelihood F at X, NaN when the
    Hessian is not positive definite."""
    x = np.asarray(x, dtype=float).ravel()
    n = x.size
    h = 1e-4 * np.maximum(1.0, np.abs(x))
    H = np.zeros((n, n))
    f0 = f(x)
    for a in range(n):
        ea = np.zeros(n)
        ea[a] = h[a]
        H[a, a] = (f(x + ea) - 2 * f0 + f(x - ea)) / h[a] ** 2
        for b in range(a + 1, n):
            eb = np.zeros(n)
            eb[b] = h[b]
            H[a, b] = (f(x + ea + eb) - f(x + ea - eb) - f(x - ea + eb) + f(x - ea - eb)) / (4 * h[a] * h[b])
            H[b, a] = H[a, b]
    if not np.all(np.isfinite(H)):
        return np.full(n, np.nan)
    try:
        L = np.linalg.cholesky(H)
    except np.linalg.LinAlgError:
        return np.full(n, np.nan)
    Ri = np.linalg.solve(L.T, np.eye(n))
    return np.sqrt(np.sum(Ri ** 2, axis=1))


# --------------------------------------------------------------------------------------------------------------------
# estimator
# --------------------------------------------------------------------------------------------------------------------

def _family_table(dist, E):
    if isinstance(dist, str):
        fam = [[dist.lower()] * E for _ in range(E)]
    else:
        if len(dist) != E or any(len(row) != E for row in dist):
            raise _err("The 'dist' option must be a family name or an E x E table of names.")
        fam = [[(str(dist[i][j]).lower() if dist[i][j] else 'weibull') for j in range(E)] for i in range(E)]
    for row in fam:
        for name in row:
            infer_smp_family(name, 'npar')  # validates the name
    return fam


def _expand_beta(be, cov, p):
    b = np.zeros(p)
    b[cov] = be
    return b


def _arc(i, j, family, theta, beta, se, prob, nevents):
    return {'from': i, 'to': j, 'family': family, 'theta': np.asarray(theta, dtype=float),
            'params': infer_smp_family(family, 'natural', theta), 'beta': beta,
            'se': np.asarray(se, dtype=float), 'prob': prob, 'nevents': int(nevents)}


def _fit_intensity_arc(family, t, ev, Z, opt):
    """Approach II, one transition: events are the sojourns that ended in j, every other sojourn out of i is
    censored at its duration (Eq. 31)."""
    q = Z.shape[1]
    npar = infer_smp_family(family, 'npar')
    d = int(np.count_nonzero(ev))

    def nll(x):
        eta = 0.0
        if q > 0:
            eta = Z @ x[npar:]
        lf, lS = _logfs(family, x[:npar], t, eta)
        v = -(np.sum(lf[ev]) + np.sum(lS[~ev]))
        return float(v) if np.isfinite(v) else np.inf

    if family == 'exp' and q == 0:
        x = np.array([np.log(d / np.sum(t))])
    else:
        x0 = np.concatenate([infer_smp_family(family, 'theta0', t[ev], np.sum(t)), np.zeros(q)])
        x = _nelder_mead(nll, x0, opt['tolx'], opt['tolf'], opt['maxiter'])
    return x[:npar], x[npar:], _hessian_se(nll, x), -nll(x)


def _fit_sojourn_state(i, dests, fam, t, to, Z, mask, opt):
    """Approach I, one state: the embedded probabilities of its destinations and the conditional sojourn law of
    each, jointly when some sojourn is censored."""
    m = len(dests)
    p = Z.shape[1]
    cov = [np.flatnonzero(mask[i - 1, dests[k] - 1, :]) for k in range(m)]
    npar = [infer_smp_family(fam[i - 1][dests[k] - 1], 'npar') for k in range(m)]
    fams = [fam[i - 1][dests[k] - 1] for k in range(m)]
    cens = to == 0
    # parameter layout: [logits of dests 2..m; theta_1; beta_1; theta_2; beta_2; ...]
    off = []
    pos = m - 1
    for k in range(m):
        off.append(pos)
        pos += npar[k] + cov[k].size

    def softmax(x):
        lg = np.concatenate([[0.0], x[:m - 1]])
        lg = lg - np.max(lg)
        return np.exp(lg) / np.sum(np.exp(lg))

    def nll_dest(k, y):
        ev = to == dests[k]
        eta = 0.0
        if cov[k].size > 0:
            eta = Z[np.ix_(ev, cov[k])] @ y[npar[k]:]
        lf, _ = _logfs(fams[k], y[:npar[k]], t[ev], eta)
        v = -np.sum(lf)
        return float(v) if np.isfinite(v) else np.inf

    def nll_state(x):
        pk = softmax(x)
        v = 0.0
        Sc = np.zeros(int(np.count_nonzero(cens)))
        for kk in range(m):
            th = x[off[kk]:off[kk] + npar[kk]]
            be = x[off[kk] + npar[kk]:off[kk] + npar[kk] + cov[kk].size]
            eta = np.zeros(t.size)
            if cov[kk].size > 0:
                eta = Z[:, cov[kk]] @ be
            lf, lS = _logfs(fams[kk], th, t, eta)
            ev = to == dests[kk]
            v = v - np.sum(np.log(pk[kk]) + lf[ev])
            Sc = Sc + pk[kk] * np.exp(lS[cens])
        v = v - np.sum(np.log(np.maximum(Sc, 1e-300)))
        return float(v) if np.isfinite(v) else np.inf

    x = np.zeros(pos)
    cnt = np.zeros(m)
    for k in range(m):
        ev = to == dests[k]
        cnt[k] = np.count_nonzero(ev)
        x0k = np.concatenate([infer_smp_family(fams[k], 'theta0', t[ev], np.sum(t[ev])), np.zeros(cov[k].size)])
        if fams[k] == 'exp' and cov[k].size == 0:
            xk = x0k
        else:
            xk = _nelder_mead(lambda y, k=k: nll_dest(k, y), x0k, opt['tolx'], opt['tolf'], opt['maxiter'])
        x[off[k]:off[k] + xk.size] = xk
    x[:m - 1] = np.log(cnt[1:] / cnt[0])
    if np.any(cens):
        x = _nelder_mead(nll_state, x, opt['tolx'], opt['tolf'], opt['maxiter'])
    ll = -nll_state(x)
    Sfull = _hessian_se(nll_state, x)
    pr = softmax(x)
    arcs = []
    for k in range(m):
        lo, hi = off[k], off[k] + npar[k] + cov[k].size
        th = x[off[k]:off[k] + npar[k]]
        beta = _expand_beta(x[off[k] + npar[k]:hi], cov[k], p)
        if np.any(cens):
            se = Sfull[lo:hi]
        else:
            se = _hessian_se(lambda y, k=k: nll_dest(k, y), x[lo:hi])
        arcs.append(_arc(i, dests[k], fams[k], th, beta, se, float(pr[k]), cnt[k]))
    return arcs, ll, pos


def infer_smp(from_: Sequence[int], to: Sequence[int], dur: Sequence[float], approach: str = 'intensity',
              dist: Any = 'weibull', covariates: Optional[np.ndarray] = None, covmask: Optional[np.ndarray] = None,
              nstates: Optional[int] = None, tolx: float = 1e-9, tolf: float = 1e-12,
              maxiter: Optional[int] = None) -> Dict[str, Any]:
    """Maximum-likelihood fit of a fully parametric semi-Markov multi-state model to right-censored sojourn data,
    under either parameterization of Asanjarani, Liquet and Nazarathy (MATLAB infer_smp).

    Args:
        from_, to, dur: one row per sojourn, coded as in the module docstring (to = 0 is censored).
        approach: 'intensity' (default) fits the transition intensities a~_ij(t) (Approach II): each transition
            i->j is a latent clock with its own law and the likelihood splits into one censored-data likelihood per
            transition (Eqs. 30-31). 'sojourn' fits Approach I: the embedded chain p_ij and the law F_ij of a
            sojourn that ends in j (Eq. 27); a censored sojourn contributes sum_j p_ij S_ij(U), so a state with
            censored rows is fitted jointly (p by a softmax) and one without in closed form for p.
        dist: family of every transition, 'weibull' (default), 'exp', 'gamma' or 'lognormal'; or an E x E table of
            family names (empty entries take 'weibull').
        covariates: n x p matrix Z of covariates, entering as exp(beta' z) on a~_ij (Eq. 33) or on alpha_ij (32).
        covmask: E x E x p boolean array selecting the covariates of each transition (default all), "+Select".
        nstates: E (default max(from_, to)).
        tolx, tolf, maxiter: Nelder-Mead tolerances (maxiter defaults to 2000 per parameter).

    Returns:
        dict with approach, nstates, ncov, arcs (list of dicts with from, to, family, theta, params, beta, se (of
        [theta; beta]), prob, nevents), loglik, nparams, aic and P (the E x E embedded jump chain at z = 0).
    """
    opt = {'tolx': float(tolx), 'tolf': float(tolf), 'maxiter': maxiter}
    from_ = np.asarray(from_).ravel()
    to = np.asarray(to).ravel()
    dur = np.asarray(dur, dtype=float).ravel()
    n = from_.size
    if to.size != n or dur.size != n or n == 0:
        raise _err('infer_smp: FROM, TO and DUR must be nonempty and of equal length.')
    if np.any((from_ < 1) | (from_ != np.round(from_))) or np.any((to < 0) | (to != np.round(to))):
        raise _err('infer_smp: FROM must hold states 1..E and TO states 1..E, or 0 for a censored sojourn.')
    from_ = from_.astype(int)
    to = to.astype(int)
    if np.any(to == from_):
        raise _err('infer_smp: a sojourn cannot end in the state it started from.')
    if np.any(~np.isfinite(dur) | (dur <= 0)):
        raise _err('infer_smp: every sojourn duration must be finite and positive.')
    E = int(nstates) if nstates is not None else int(max(from_.max(), to.max()))
    if max(from_.max(), to.max()) > E:
        raise _err("infer_smp: a state exceeds 'nstates'.")
    Z = np.zeros((n, 0)) if covariates is None else np.asarray(covariates, dtype=float)
    if Z.ndim == 1:
        Z = Z.reshape(-1, 1)
    if Z.shape[0] != n or not np.all(np.isfinite(Z)):
        raise _err('infer_smp: the covariates must be a finite n x p matrix, one row per sojourn.')
    p = Z.shape[1]
    if covmask is None:
        mask = np.ones((E, E, p), dtype=bool)
    else:
        mask = np.asarray(covmask, dtype=bool)
        if mask.ndim == 2:
            mask = mask[:, :, None]
        if p > 0 and mask.shape != (E, E, p):
            raise _err('infer_smp: the covariate mask must be E x E x p.')
    fam = _family_table(dist, E)
    approach = str(approach).lower()
    if approach not in ('intensity', 'sojourn'):
        raise _err("infer_smp: the approach must be 'intensity' or 'sojourn'.")

    arcs: List[Dict[str, Any]] = []
    loglik = 0.0
    nparams = 0
    for i in range(1, E + 1):
        rows = np.flatnonzero(from_ == i)
        if rows.size == 0:
            continue
        dests = sorted(set(int(v) for v in to[rows] if v > 0))
        if not dests:
            continue
        if approach == 'intensity':
            for j in dests:
                cov = np.flatnonzero(mask[i - 1, j - 1, :])
                ev = to[rows] == j
                th, be, se, ll = _fit_intensity_arc(fam[i - 1][j - 1], dur[rows], ev, Z[np.ix_(rows, cov)], opt)
                arcs.append(_arc(i, j, fam[i - 1][j - 1], th, _expand_beta(be, cov, p), se, np.nan,
                                 np.count_nonzero(ev)))
                loglik += ll
                nparams += th.size + cov.size
        else:
            sarcs, ll, npar = _fit_sojourn_state(i, dests, fam, dur[rows], to[rows], Z[rows, :], mask, opt)
            arcs.extend(sarcs)
            loglik += ll
            nparams += npar
    P = np.zeros((E, E))
    if approach == 'sojourn':
        for a in arcs:
            P[a['from'] - 1, a['to'] - 1] = a['prob']
    else:
        from line_solver.api.mc.smp_stage import smp_stage_quad
        for i in range(1, E + 1):
            idx = [a for a in arcs if a['from'] == i]
            if not idx:
                continue
            stage_arcs = [None] * E
            for a in idx:
                stage_arcs[a['to'] - 1] = infer_smp_family(a['family'], 'dist', a['theta'], 0.0)
            P[i - 1, :] = smp_stage_quad(stage_arcs, None)[0]
        for a in arcs:
            a['prob'] = float(P[a['from'] - 1, a['to'] - 1])
    return {'approach': approach, 'nstates': E, 'ncov': p, 'arcs': arcs, 'loglik': float(loglik),
            'nparams': int(nparams), 'aic': float(2 * nparams - 2 * loglik), 'P': P}


# --------------------------------------------------------------------------------------------------------------------
# Environment, hazards, Nelson-Aalen
# --------------------------------------------------------------------------------------------------------------------

def _resolve_z(fit, z):
    z = np.zeros(fit['ncov']) if z is None else np.asarray(z, dtype=float).ravel()
    if z.size == 0:
        z = np.zeros(fit['ncov'])
    if z.size != fit['ncov']:
        raise _err("'z' must have %d entries, one per covariate." % fit['ncov'])
    return z


def infer_smp_env(fit: Dict[str, Any], models: Sequence[Any], name: str = 'SMPFit',
                  names: Optional[Sequence[str]] = None, types: Optional[Sequence[str]] = None,
                  z: Optional[Sequence[float]] = None):
    """The Environment of an infer_smp fit, with models[e] the Network of state e+1 (MATLAB infer_smp_env).

    An 'intensity' fit becomes competing arcs (add_transition), each the fitted latent clock of its transition; a
    'sojourn' fit becomes kernel arcs (add_kernel_transition) with the fitted embedded probability and conditional
    sojourn law. Either is solved by SolverENV method 'smp'. names defaults to 'S1'..'SE', types to 'stage', and z
    (default 0, the baseline) evaluates the proportional-hazards factors; a gamma or lognormal arc with a covariate
    effect is refused for z != 0.
    """
    from line_solver.environment import Environment
    E = fit['nstates']
    if len(models) != E:
        raise _err('infer_smp_env: MODELS must hold %d networks, one per state.' % E)
    names = ['S%d' % (e + 1) for e in range(E)] if not names else list(names)
    types = ['stage'] * E if not types else list(types)
    if len(names) != E or len(types) != E:
        raise _err("infer_smp_env: 'names' and 'types' must have %d entries." % E)
    z = _resolve_z(fit, z)
    env = Environment(name, E)
    for e in range(E):
        env.add_stage(e, names[e], types[e], models[e])
    for a in fit['arcs']:
        d = infer_smp_family(a['family'], 'dist', a['theta'], float(np.dot(a['beta'], z)))
        if fit['approach'] == 'sojourn':
            env.add_kernel_transition(a['from'] - 1, a['to'] - 1, a['prob'], d)
        else:
            env.add_transition(a['from'] - 1, a['to'] - 1, d)
    return env


def infer_smp_hazard(fit: Dict[str, Any], t: Sequence[float], z: Optional[Sequence[float]] = None):
    """Both hazard functions of every transition of an infer_smp fit on the instants t > 0 (MATLAB
    infer_smp_hazard, Asanjarani et al. Eqs. 11-15).

    Returns a list aligned with fit['arcs'] of dicts with from, to and, aligned with t:
      intensity   a~_ij(t), the transition intensity
      sojourn     alpha_ij(t) = f_ij(t)/S_ij(t), the hazard of the conditional sojourn law
      cumulative  A~_ij(t) = int_0^t a~_ij(s) ds
      cif         CIF_ij(t) = P(sojourn <= t, next state j)
    related by a~_ij = p_ij f_ij / S_i. An 'intensity' fit has a~ and A~ in closed form and the CIF by
    smp_stage_cif quadrature, so alpha_ij = a~_ij S_i / (p_ij - CIF_ij). A 'sojourn' fit has alpha and the CIF in
    closed form, a~ from the relation, and A~ as a midpoint sum on [0, logspace(log10(T_max)-8, log10(T_max), 2001)]
    joined with linspace(0, T_max, 20001) and t.
    """
    from line_solver.api.mc.smp_stage import smp_stage_cif, smp_stage_quad
    z = _resolve_z(fit, z)
    t = np.asarray(t, dtype=float).ravel()
    if t.size == 0 or np.any(~np.isfinite(t) | (t <= 0)) or np.any(np.diff(t) <= 0):
        raise _err('infer_smp_hazard: T must be ascending, finite and positive.')
    E = fit['nstates']
    out = {}
    for i in sorted(set(a['from'] for a in fit['arcs'])):
        idx = [a for a in fit['arcs'] if a['from'] == i]
        m = len(idx)
        lf = np.zeros((t.size, m))
        lS = np.zeros((t.size, m))
        for k, a in enumerate(idx):
            lf[:, k], lS[:, k] = _logfs(a['family'], a['theta'], t, float(np.dot(a['beta'], z)))
        h = np.exp(lf - lS)
        if fit['approach'] == 'intensity':
            stage_arcs = [None] * E
            for a in idx:
                stage_arcs[a['to'] - 1] = infer_smp_family(a['family'], 'dist', a['theta'],
                                                           float(np.dot(a['beta'], z)))
            P = smp_stage_quad(stage_arcs, None)[0]
            C, _ = smp_stage_cif(stage_arcs, None, t)
            Si = np.exp(np.sum(lS, axis=1))
            for k, a in enumerate(idx):
                cif = C[a['to'] - 1, :]
                out[(i, a['to'])] = {'from': i, 'to': a['to'], 'intensity': h[:, k],
                                     'sojourn': h[:, k] * Si / np.maximum(P[a['to'] - 1] - cif, 0.0),
                                     'cumulative': -lS[:, k], 'cif': cif}
        else:
            pk = np.array([a['prob'] for a in idx])
            Si = np.exp(lS) @ pk
            tmax = t[-1]
            g = np.unique(np.concatenate([[0.0], np.logspace(np.log10(tmax) - 8, np.log10(tmax), 2001),
                                          np.linspace(0.0, tmax, 20001), t]))
            gm = (g[:-1] + g[1:]) / 2.0
            lfm = np.zeros((gm.size, m))
            lSm = np.zeros((gm.size, m))
            for k, a in enumerate(idx):
                lfm[:, k], lSm[:, k] = _logfs(a['family'], a['theta'], gm, float(np.dot(a['beta'], z)))
            Sim = np.exp(lSm) @ pk
            at = np.searchsorted(g, t)
            for k, a in enumerate(idx):
                am = pk[k] * np.exp(lfm[:, k]) / Sim
                cum = np.concatenate([[0.0], np.cumsum(am * np.diff(g))])
                out[(i, a['to'])] = {'from': i, 'to': a['to'], 'intensity': pk[k] * np.exp(lf[:, k]) / Si,
                                     'sojourn': h[:, k], 'cumulative': cum[at],
                                     'cif': pk[k] * (1.0 - np.exp(lS[:, k]))}
    return [out[(a['from'], a['to'])] for a in fit['arcs']]


def infer_smp_nelson_aalen(from_: Sequence[int], to: Sequence[int], dur: Sequence[float],
                           nstates: Optional[int] = None) -> List[Dict[str, Any]]:
    """Nelson-Aalen estimate of the cumulative transition intensity A~_ij(t) of every observed transition, on the
    clock reset at each jump, from the sojourn data of infer_smp (MATLAB infer_smp_nelson_aalen). The risk set at t of
    i->j is the number of sojourns in i of duration at least t: the nonparametric benchmark of the 'intensity'
    approach (Asanjarani et al., Sec. 4).

    Returns a list, one entry per observed transition, of dicts with from, to, time (distinct event times,
    ascending), A (the estimate there, right-continuous) and var (the variance sum d/Y^2).
    """
    from_ = np.asarray(from_).ravel()
    to = np.asarray(to).ravel()
    dur = np.asarray(dur, dtype=float).ravel()
    if to.size != from_.size or dur.size != from_.size or from_.size == 0:
        raise _err('infer_smp_nelson_aalen: FROM, TO and DUR must be nonempty and of equal length.')
    if np.any(~np.isfinite(dur) | (dur <= 0)) or np.any(from_ < 1) or np.any(to < 0) or np.any(to == from_):
        raise _err('infer_smp_nelson_aalen: invalid sojourn data: see infer_smp for the coding.')
    from_ = from_.astype(int)
    to = to.astype(int)
    E = int(nstates) if nstates is not None else int(max(from_.max(), to.max()))
    out = []
    for i in range(1, E + 1):
        rows = from_ == i
        ti = dur[rows]
        di = to[rows]
        for j in sorted(set(int(v) for v in di if v > 0)):
            tev = np.unique(ti[di == j])
            A = np.zeros(tev.size)
            V = np.zeros(tev.size)
            a = 0.0
            v = 0.0
            for k, tk in enumerate(tev):
                d = np.count_nonzero((ti == tk) & (di == j))
                Y = np.count_nonzero(ti >= tk)
                a += d / Y
                v += d / Y ** 2
                A[k] = a
                V[k] = v
            out.append({'from': i, 'to': j, 'time': tev, 'A': A, 'var': V})
    return out

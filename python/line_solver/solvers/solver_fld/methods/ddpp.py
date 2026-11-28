"""
Refined mean-field (O(1/N)) steady state of the matrix fluid drift,
backing ``options.method='ddpp'``.

The model is read as one member of a DENSITY-DEPENDENT POPULATION PROCESS
(Kurtz): the state is the job count x_a of every (station, class, phase)
coordinate, a jump moves one job from coordinate a to coordinate b at rate
``theta_a(x) * W(a, b)``, with W the matrix drift of Ruuskanen et al. (PEVA 151,
2021) and

    theta_a(x) = x_a * min(1, c_i / X_i),   X_i = sum of x over station i

(``theta_a = x_a`` at an infinite server). THE SYSTEM SIZE N IS THE TOTAL CLOSED
POPULATION; the family scales every chain population and every finite server
count by the same factor, so the fixed point x* in job counts is the same for
every member and the correction V below is N-independent in job counts.

Gast and Van Houdt (POMACS 1(2), 2017): E[X] = x* + V + O(1/N) with

    J W + W J' + Q = 0
    V = -J^{-1} (1/2) sum_{jk} d2F/dx_j dx_k W_jk

solved on an orthonormal basis of the jump span (Allmeier and Gast, rmf_tool,
PER 49(4), 2022), with analytic derivatives. The rates are refined to the same
order, so the corrected throughputs balance flow exactly.

The correction is nonzero only at a saturated MULTICLASS PS/FCFS station. A
single-class exponential network has a piecewise-linear drift, and a single-class
phase-type service has a vanishing Hessian contraction (Cov(x_a,X)/Var(X) =
x_a/X), so V = 0 for both, and the refined result is insensitive to the service
distribution beyond its mean, as PS itself is. A fixed point on a kink
(X_i = c_i) or an unstable one raises FluidNonHyperbolicError.

Native-Python twin of MATLAB ``solver_fluid_ddpp.m``: same state encoding, same
pseudo-transient continuation, same polish and same checks, so the codebases
agree to solver precision.
"""

import time

import numpy as np
from scipy.linalg import solve_sylvester

from line_solver.api.sn import SchedStrategy
from line_solver.api.io.errors import LineNumericalError, LineUnsupportedValueError
from ..options import FLDResult
from ..ddpp_admits import fluid_ddpp_admits, ddpp_pair_active, _sched_of, _proc_of
from .minnormal import FluidNonHyperbolicError

_EPS = np.finfo(float).eps
_REALMIN = np.finfo(float).tiny


def _theta(x, members, c):
    th = x.copy()
    for i, S in enumerate(members):
        if S.size == 0 or not np.isfinite(c[i]):
            continue
        X = float(np.sum(x[S]))
        if X > c[i]:
            th[S] = c[i] * x[S] / X
    return th


def _dtheta(x, members, c):
    n = x.size
    D = np.eye(n)
    for i, S in enumerate(members):
        if S.size == 0 or not np.isfinite(c[i]):
            continue
        X = float(np.sum(x[S]))
        if X > c[i]:
            m = S.size
            D[np.ix_(S, S)] = c[i] * (np.eye(m) / X - np.outer(x[S], np.ones(m)) / X ** 2)
    return D


def _hesscontract(x, members, c, Sigma):
    """(1/2) sum_jk d2theta_a/dx_j dx_k Sigma_jk, nonzero at saturated stations only."""
    bh = np.zeros(x.size)
    for i, S in enumerate(members):
        if S.size == 0 or not np.isfinite(c[i]):
            continue
        X = float(np.sum(x[S]))
        if X > c[i]:
            row = np.sum(Sigma[np.ix_(S, S)], axis=1)
            tot = float(np.sum(row))
            bh[S] = c[i] * (-row / X ** 2 + x[S] * tot / X ** 3)
    return bh


def _steplimit(x, dx):
    """Largest step in (0, 1] that keeps the state nonnegative, backed off by 0.9."""
    neg = (dx < 0) & (x + dx < 0)
    if np.any(neg):
        return min(1.0, 0.9 * float(np.min(-x[neg] / dx[neg])))
    return 1.0


def _basis(D):
    """Orthonormal basis of range(D) by SVD, with the rank tolerance of MATLAB orth."""
    if D.size == 0:
        return np.zeros((D.shape[0], 0))
    U, s, _ = np.linalg.svd(D, full_matrices=False)
    tol = max(D.shape) * (np.max(s) if s.size else 0.0) * _EPS
    return U[:, s > tol]


def _pie_of(sn, i, r, D0, D1):
    pie = getattr(sn, 'pie', None)
    vec = None
    try:
        if isinstance(pie, dict):
            vec = pie.get(i, {}).get(r)
        elif pie is not None:
            vec = pie[i][r]
    except (IndexError, KeyError, TypeError):
        vec = None
    if vec is not None:
        vec = np.ravel(np.asarray(vec, dtype=float))
        if vec.size == D0.shape[0]:
            return vec
    from line_solver.api.mam import map_pie
    return np.ravel(np.asarray(map_pie(D0, D1), dtype=float))


def fluid_ddpp_hyperbolic(sn, options):
    """(ok, reason, errid): does the fluid fixed point admit the 1/N expansion?

    The model class is static (``fluid_ddpp_admits``), but whether the fixed
    point is smooth and exponentially stable is a property of the numbers: a
    closed Delay -> FCFS repairman with N=3, think rate 1 and service rate 2
    puts exactly one job at the single server, on the kink of min(1, c/X). The
    support gate asks this after the static predicate, so findSolver does not
    offer a run that would refuse. Runs the solver up to its hyperbolicity
    checks and no further. MATLAB twin: ``fluid_ddpp_hyperbolic.m``.
    """
    try:
        solver_fluid_ddpp(sn, options, probe=True)
    except FluidNonHyperbolicError as err:
        return False, str(err), 'LINE:numerical:FluidNonHyperbolic'
    except LineNumericalError as err:
        return False, str(err), getattr(err, 'error_id', None) or 'LINE:numerical:NonConvergence'
    return True, '', ''


def solver_fluid_ddpp(sn, options, probe=False):
    """Refined steady state. Returns (QN, UN, RN, TN, xR, iters, runtime, info).

    With ``probe=True`` it stops after the fixed point has passed the kink and
    stability checks and returns None (see ``fluid_ddpp_hyperbolic``).
    """
    t0 = time.time()
    M = int(sn.nstations)
    K = int(sn.nclasses)

    ok, why, errid = fluid_ddpp_admits(sn, options)
    if not ok:
        if errid.startswith('LINE:numerical'):
            raise LineNumericalError(why, error_id=errid)
        raise LineUnsupportedValueError(why, error_id=errid)

    # -- state encoding: one coordinate per (station, class, phase)
    idx = [[None] * K for _ in range(M)]
    st, cl, exit_rate = [], [], []
    procs = {}
    n = 0
    for i in range(M):
        for r in range(K):
            if not ddpp_pair_active(sn, i, r):
                continue
            proc = _proc_of(sn, i, r)
            D0 = np.atleast_2d(np.asarray(proc[0], dtype=float))
            D1 = np.atleast_2d(np.asarray(proc[1], dtype=float))
            procs[(i, r)] = (D0, D1)
            npk = D1.shape[0]
            idx[i][r] = np.arange(n, n + npk)
            st += [i] * npk
            cl += [r] * npk
            exit_rate += list(np.sum(D1, axis=1))
            n += npk
    st = np.asarray(st, dtype=int)
    cl = np.asarray(cl, dtype=int)
    exit_rate = np.asarray(exit_rate, dtype=float)

    # -- jump rates per unit theta, self-loops dropped
    from line_solver.api.sn.transforms import sn_rt_stations
    P = np.asarray(sn_rt_stations(sn)[0], dtype=float)
    pies = {key: _pie_of(sn, key[0], key[1], *procs[key]) for key in procs}
    Woff = np.zeros((n, n))
    for i in range(M):
        for r in range(K):
            ia = idx[i][r]
            if ia is None:
                continue
            D0 = procs[(i, r)][0]
            for k in range(ia.size):
                for kk in range(ia.size):
                    if kk != k and D0[k, kk] > 0:
                        Woff[ia[k], ia[kk]] += D0[k, kk]
                if exit_rate[ia[k]] <= 0:
                    continue
                for j in range(M):
                    for s in range(K):
                        p = P[i * K + r, j * K + s]
                        ib = idx[j][s]
                        if p <= 0 or ib is None:
                            continue
                        pie = pies[(j, s)]
                        for kk in range(ib.size):
                            if ib[kk] != ia[k] and pie[kk] > 0:
                                Woff[ia[k], ib[kk]] += exit_rate[ia[k]] * p * pie[kk]
    Wd = Woff - np.diag(np.sum(Woff, axis=1))
    rate_scale = max(float(np.max(np.abs(Wd))) if Wd.size else 0.0, 1e-12)

    c = np.ravel(np.asarray(sn.nservers, dtype=float))
    members = [np.where(st == i)[0] for i in range(M)]

    # -- reduced basis: orthonormal span of the jump directions
    ja, jb = np.nonzero(Woff > 0)
    order = np.lexsort((ja, jb))  # column-major order, as MATLAB find()
    ja, jb = ja[order], jb[order]
    Djump = np.zeros((n, ja.size))
    for e in range(ja.size):
        Djump[ja[e], e] = -1.0
        Djump[jb[e], e] += 1.0
    Pb = _basis(Djump)
    d = Pb.shape[1]

    # -- initial state: each class population on its reference station
    x = np.zeros(n)
    Ntot = 0.0
    njobs = np.ravel(np.asarray(sn.njobs, dtype=float))
    refstat = np.ravel(np.asarray(sn.refstat)).astype(int)
    for r in range(K):
        Nr = njobs[r]
        if not (np.isfinite(Nr) and Nr > 0):
            continue
        ref = int(refstat[r])
        if idx[ref][r] is None:
            raise LineUnsupportedValueError(
                "Class %d has no service process at its reference station, so its population "
                "has no coordinate to start from." % r, error_id='LINE:input:Model')
        x[idx[ref][r]] += Nr * pies[(ref, r)]
        Ntot += Nr

    # -- fixed point: pseudo-transient continuation, then Newton on the reduced system
    iter_max = max(100, int(getattr(options, 'iter_max', 100) or 100))
    tolF = 1e-12 * rate_scale * max(1.0, Ntot)
    h = 1.0 / rate_scale
    hmax = 1e10 / rate_scale
    F = Wd.T @ _theta(x, members, c)
    nF = float(np.max(np.abs(F))) if n else 0.0
    iters = 0
    I = np.eye(n)
    while nF > tolF and iters < iter_max:
        iters += 1
        J = Wd.T @ _dtheta(x, members, c)
        dx = np.linalg.solve(I / h - J, F)
        x = x + _steplimit(x, dx) * dx
        x[x < 0] = 0.0
        Fnew = Wd.T @ _theta(x, members, c)
        nFnew = float(np.max(np.abs(Fnew)))
        ratio = nF / max(nFnew, _REALMIN)
        h = min(hmax, h * min(10.0, max(0.5, ratio)))
        F, nF = Fnew, nFnew
    for _ in range(3):
        if d == 0:
            break
        J = Wd.T @ _dtheta(x, members, c)
        Jr = Pb.T @ J @ Pb
        if 1.0 / np.linalg.cond(Jr, 1) < _EPS:
            break
        dx = -Pb @ np.linalg.solve(Jr, Pb.T @ F)
        x = x + _steplimit(x, dx) * dx
        x[x < 0] = 0.0
        F = Wd.T @ _theta(x, members, c)
    nF = float(np.max(np.abs(F))) if n else 0.0
    if not nF <= 1e3 * tolF:
        raise LineNumericalError(
            "The fluid fixed point was not found in %d continuation steps (drift residual %.3g "
            "against a tolerance of %.3g)." % (iters, nF, 1e3 * tolF),
            error_id='LINE:numerical:NonConvergence')

    # -- the expansion needs a smooth, hyperbolic fixed point
    for i in range(M):
        if np.isfinite(c[i]) and members[i].size:
            Xi = float(np.sum(x[members[i]]))
            if abs(Xi - c[i]) <= 1e-6 * max(1.0, c[i]):
                raise FluidNonHyperbolicError(
                    "The fluid fixed point puts %.6g jobs at station %d, which has %d servers: "
                    "the drift has a kink there, so the 1/N expansion has no Jacobian to expand "
                    "around. Use options.method='minnormal' or an exact solver."
                    % (Xi, i, int(c[i])), error_id='LINE:numerical:FluidNonHyperbolic')
    Dth = _dtheta(x, members, c)
    J = Wd.T @ Dth
    Jr = Pb.T @ J @ Pb
    if d > 0:
        lam = float(np.max(np.real(np.linalg.eigvals(Jr))))
        if lam >= -np.sqrt(_EPS) * rate_scale:
            raise FluidNonHyperbolicError(
                "The fluid fixed point is not exponentially stable on the reachable subspace "
                "(largest Jacobian eigenvalue has real part %g), so the stationary covariance "
                "and the 1/N correction do not exist." % lam,
                error_id='LINE:numerical:FluidNonHyperbolic')
    if probe:
        return None

    # -- noise covariance and its Lyapunov solve on the jump span
    th0 = _theta(x, members, c)
    Rj = th0[:, None] * Woff
    Qn = np.diag(np.sum(Rj, axis=0)) + np.diag(np.sum(Rj, axis=1)) - Rj - Rj.T
    Qr = Pb.T @ Qn @ Pb
    Qr = (Qr + Qr.T) / 2
    if d > 0:
        Wr = solve_sylvester(Jr, Jr.T, -Qr)
        Wr = (Wr + Wr.T) / 2
    else:
        Wr = np.zeros((0, 0))
    Sigma = Pb @ Wr @ Pb.T
    Sigma = (Sigma + Sigma.T) / 2

    # -- Hessian contraction and the correction
    bh = _hesscontract(x, members, c, Sigma)
    b = Wd.T @ bh
    V = -Pb @ np.linalg.solve(Jr, Pb.T @ b) if d > 0 else np.zeros(n)
    if np.linalg.norm(V) > 0.5 * max(np.linalg.norm(x), np.sqrt(_EPS)):
        raise LineNumericalError(
            "The 1/N correction (norm %.3g) is not small against the fluid fixed point (norm "
            "%.3g), so the expansion is outside its range of validity at this population."
            % (np.linalg.norm(V), np.linalg.norm(x)), error_id='LINE:numerical:Accuracy')
    thR = th0 + Dth @ V + bh
    xR = x + V

    QN, UN, TN = _metrics(xR, thR, st, cl, exit_rate, c, M, K, sn)
    QNf, UNf, TNf = _metrics(x, th0, st, cl, exit_rate, c, M, K, sn)
    RN = np.zeros((M, K))
    pos = TN > 0
    RN[pos] = QN[pos] / TN[pos]
    info = {'x': x, 'V': V, 'Sigma': Sigma, 'Jr': Jr, 'basis': Pb,
            'QNfluid': QNf, 'UNfluid': UNf, 'TNfluid': TNf,
            'thetaFluid': th0, 'thetaRefined': thR, 'N': Ntot, 'servers': c,
            'station': st, 'class': cl, 'residual': nF, 'rateScale': rate_scale}
    return QN, UN, RN, TN, xR, iters, time.time() - t0, info


def _metrics(x, th, st, cl, exit_rate, c, M, K, sn):
    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    TN = np.zeros((M, K))
    for a in range(x.size):
        i, r = st[a], cl[a]
        QN[i, r] += x[a]
        TN[i, r] += exit_rate[a] * th[a]
        if np.isfinite(c[i]):
            UN[i, r] += th[a] / c[i]
    for i in range(M):
        if _sched_of(sn, i) == SchedStrategy.INF:
            UN[i, :] = QN[i, :]
    return QN, UN, TN


class DdppSolver:
    """SolverFLD method 'ddpp': refined mean field of the matrix fluid drift."""

    def __init__(self, sn, options):
        self.sn = sn
        self.options = options

    def solve(self) -> FLDResult:
        sn = self.sn
        QN, UN, RN, TN, xR, iters, runtime, info = solver_fluid_ddpp(sn, self.options)
        M, K = QN.shape
        CN = np.sum(RN, axis=0, keepdims=True)
        XN = np.zeros((1, K))
        refstat = np.ravel(np.asarray(sn.refstat)).astype(int)
        for k in range(K):
            XN[0, k] = TN[refstat[k], k]
        from line_solver.api.sn.getters import sn_get_arvr_from_tput
        from line_solver.api.sn.transforms import sn_get_residt_from_respt
        AN = sn_get_arvr_from_tput(sn, TN)
        WN = sn_get_residt_from_respt(sn, RN, None)
        t_end = 1.0 / info['rateScale']
        t = np.array([0.0, t_end])
        QNt = {(i, k): QN[i, k] * np.ones(2) for i in range(M) for k in range(K)}
        UNt = {(i, k): UN[i, k] * np.ones(2) for i in range(M) for k in range(K)}
        TNt = {(i, k): TN[i, k] * np.ones(2) for i in range(M) for k in range(K)}
        result = FLDResult(QN=QN, UN=UN, RN=RN, TN=TN, CN=CN, XN=XN, AN=AN, WN=WN,
                           t=t, QNt=QNt, UNt=UNt, TNt=TNt, xvec=xR, iterations=iters,
                           runtime=runtime, method='ddpp')
        result.ddpp = info
        return result

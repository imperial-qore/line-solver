"""
Matrix product-form solution of the MMAP[K]/G[K]/1 LCFS-PR queue.

THE METHOD, Takine (2002). With C = D0, D_k = D^(k) and F_k the service law of
type k, let Q be the minimal solution of

    Q = C + sum_k D_k F_k(Q),      F_k(Q) = int_0^inf exp(Qx) dF_k(x),

the generator of the arrival phase with the busy periods excised (the same
matrix as He's U in qsys_mmapgk1), and kappa its stationary vector. With
beta_k = D_k e E[S_k], Takine's Theorem 1 gives the rate matrices

    R_k = (beta_k kappa + D_k (I - F_k(Q))) (e kappa - Q)^-1,  R = sum_k R_k,

and the joint distribution of the per-class numbers in system has the matrix
product form y(n) = sum_k y(n - e_k) R_k, y(0) = (1 - rho) kappa. From it:

    P(N = n)      = (1 - rho) kappa R^n e,
    P(Y_k = m)    = (1 - rho) kappa (A_k R_k)^m A_k e,  A_k = (I - R + R_k)^-1,
    E[Y_k]        = pi R_k (I - R)^-1 e,

with pi the stationary vector of C + D. A type-k sojourn under LCFS-PR is the
sub-busy period its own service generates, so its transform is

    E[exp(-s W_k)] = pi D_k F_k(Q*(s)) e / lambda_k,
    Q*(s) = C - sI + sum_j D_j F_j(Q*(s)),

evaluated at complex s for the CDF by Euler inversion.

Reference:
    T. Takine, "Matrix product-form solution for an LCFS-PR single-server queue
    with multiple arrival streams governed by a Markov chain", Queueing Systems
    42(2):131-151, 2002.
    Original MATLAB: matlab/src/api/qsys/qsys_mmapgk1_lcfspr.m
"""

from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence

import numpy as np

from .mmapgk1 import _euler_invert, _matrix_lst, _stat_left_null, _svc_mean


@dataclass
class MmapGk1LcfsprResult:
    """Result structure for the MMAP[K]/G[K]/1 LCFS-PR analysis."""
    lambdas: np.ndarray
    arrivalRate: float
    utilization: float
    Q: np.ndarray
    kappa: np.ndarray
    Rk: List[np.ndarray]
    R: np.ndarray
    classMeanQueueLength: np.ndarray
    meanQueueLength: float
    meanSojournTime: np.ndarray
    queueLengthDistr: Optional[np.ndarray]
    classQueueLengthDistr: Optional[np.ndarray]
    respLST: Callable[[complex], np.ndarray]
    respCDF: Optional[np.ndarray]
    respPoints: Optional[np.ndarray]
    analyzer: str


def _fixed_point(base: np.ndarray, Dk: List[np.ndarray], svc: Sequence, tol: float,
                 iter_max: int = 10000, quad_nodes: int = 120):
    """Minimal solution of X = base + sum_k D_k F_k(X), iterated from base."""
    K = len(Dk)
    X = base.copy()
    FX = [None] * K
    for _ in range(iter_max):
        Xnew = base.copy()
        for k in range(K):
            FX[k] = _matrix_lst(svc[k], X, quad_nodes)
            Xnew = Xnew + Dk[k] @ FX[k]
        done = np.max(np.abs(Xnew - X)) <= tol
        X = Xnew
        if done:
            break
    return X, FX


def _resp_lst(D0: np.ndarray, Dk: List[np.ndarray], svc: Sequence, pi_arr: np.ndarray,
              lambdas: np.ndarray, s: complex, tol: float, quad_nodes: int = 120) -> np.ndarray:
    """
    Per-type sojourn LST pi D_k F_k(Q*(s)) e / lambda_k, with Q*(s) the minimal
    solution of Q* = C - sI + sum_j D_j F_j(Q*). For Re(s) > 0 the iteration
    from C - sI converges as the real one does.
    """
    K = len(Dk)
    ma = D0.shape[0]
    if abs(s) < 1e-14:
        return np.ones(K)
    if np.iscomplexobj(s) or isinstance(s, complex):
        base = D0.astype(complex) - s * np.eye(ma)
    else:
        base = D0 - float(s) * np.eye(ma)
    Qs, _ = _fixed_point(base, Dk, svc, tol, quad_nodes=quad_nodes)
    e = np.ones(ma)
    w = np.ones(K, dtype=Qs.dtype)
    for k in range(K):
        if lambdas[k] > 0:
            w[k] = (pi_arr @ Dk[k] @ _matrix_lst(svc[k], Qs, quad_nodes) @ e) / lambdas[k]
    return w


def qsys_mmapgk1_lcfspr(MMAP: Sequence, svc: Sequence, n_max: Optional[int] = None,
                        w_points: Optional[Sequence[float]] = None, quad_nodes: int = 120,
                        tol: float = 1e-12) -> MmapGk1LcfsprResult:
    """
    Analyze an MMAP[K]/G[K]/1 queue with preemptive-resume LCFS service.

    Args:
        MMAP: LINE convention [D0, D1, D^(1), ..., D^(K)] with D1 = sum_k D^(k)
        svc: K service laws, in any form qsys_mmapgk1 accepts: a LINE
            Distribution, a [D0s, D1s] phase-type pair, or a dict
            {'lst': handle, 'moments': [E[S], ...]} whose handle admits a
            COMPLEX argument. The laws may be general.
        n_max: if given, also return P(N = n) and P(Y_k = m) on 0..n_max
        w_points: times at which to evaluate the per-type sojourn time CDF
        quad_nodes: grid order for a law with no closed-form matrix transform
            (max(quad_nodes, 20) * 20 Stieltjes cells, default 120)
        tol: tolerance of the fixed-point iterations for Q and Q*(s)

    Returns:
        MmapGk1LcfsprResult
    """
    K = len(MMAP) - 2
    if K < 1:
        raise ValueError("The MMAP must carry at least one marked arrival block")
    if len(svc) != K:
        raise ValueError("One service law per marked type is required "
                         "(%d given, %d types)" % (len(svc), K))
    D0 = np.atleast_2d(np.asarray(MMAP[0], dtype=float))
    ma = D0.shape[0]
    e = np.ones(ma)
    I = np.eye(ma)
    Dk = [np.atleast_2d(np.asarray(MMAP[k + 2], dtype=float)) for k in range(K)]
    Dsum = D0.copy()
    for k in range(K):
        Dsum = Dsum + Dk[k]

    pi_arr = _stat_left_null(Dsum)
    lambdas = np.array([float(pi_arr @ Dk[k] @ e) for k in range(K)])
    mean_s = np.array([_svc_mean(svc[k]) for k in range(K)])
    rho = float(np.sum(lambdas * mean_s))
    if rho >= 1.0 - np.finfo(float).eps:
        raise ValueError("The load %g of the system is not below one" % rho)

    Q, _ = _fixed_point(D0, Dk, svc, tol, quad_nodes=quad_nodes)
    # Q e = 0 holds at the fixed point but only to the iteration tolerance in the
    # iterate; restore it so that kappa and (e kappa - Q)^-1 are those of a
    # proper generator, and take the F_k(Q) at the restored matrix.
    Q = Q - np.diag(Q.sum(axis=1))
    FQ = [_matrix_lst(svc[k], Q, quad_nodes) for k in range(K)]
    kappa = _stat_left_null(Q)

    # Rate matrices (Takine, Theorem 1)
    Z = np.linalg.inv(np.outer(e, kappa) - Q)
    Rk = []
    R = np.zeros((ma, ma))
    for k in range(K):
        betak = Dk[k] @ e * mean_s[k]
        Rk.append((np.outer(betak, kappa) + Dk[k] @ (I - FQ[k])) @ Z)
        R = R + Rk[k]
    IRinv = np.linalg.inv(I - R)

    class_ql = np.array([float(pi_arr @ Rk[k] @ IRinv @ e) for k in range(K)])
    class_ql = np.maximum(class_ql, 0.0)
    mean_st = np.zeros(K)
    pos = lambdas > 0
    mean_st[pos] = class_ql[pos] / lambdas[pos]

    ql_distr = None
    class_ql_distr = None
    if n_max is not None:
        n_max = int(n_max)
        y0 = (1 - rho) * kappa
        ql_distr = np.zeros(n_max + 1)
        v = y0.copy()
        for n in range(n_max + 1):
            ql_distr[n] = v @ e
            v = v @ R
        class_ql_distr = np.zeros((K, n_max + 1))
        for k in range(K):
            Ak = np.linalg.inv(I - R + Rk[k])
            Ake = Ak @ e
            ARk = Ak @ Rk[k]
            v = y0.copy()
            for m in range(n_max + 1):
                class_ql_distr[k, m] = v @ Ake
                v = v @ ARk
        ql_distr = np.maximum(ql_distr, 0.0)
        class_ql_distr = np.maximum(class_ql_distr, 0.0)

    def resp_lst(s: complex) -> np.ndarray:
        return _resp_lst(D0, Dk, svc, pi_arr, lambdas, s, tol, quad_nodes)

    resp_cdf = None
    pts = None
    if w_points is not None:
        pts = np.asarray(w_points, dtype=float).ravel()
        resp_cdf = np.zeros((K, pts.size))
        for it, t in enumerate(pts):
            for k in range(K):
                resp_cdf[k, it] = _euler_invert(lambda s, k=k: resp_lst(s)[k], float(t))
        resp_cdf = np.clip(resp_cdf, 0.0, 1.0)

    return MmapGk1LcfsprResult(
        lambdas=lambdas,
        arrivalRate=float(np.sum(lambdas)),
        utilization=rho,
        Q=Q,
        kappa=kappa,
        Rk=Rk,
        R=R,
        classMeanQueueLength=class_ql,
        meanQueueLength=float(np.sum(class_ql)),
        meanSojournTime=mean_st,
        queueLengthDistr=ql_distr,
        classQueueLengthDistr=class_ql_distr,
        respLST=resp_lst,
        respCDF=resp_cdf,
        respPoints=pts,
        analyzer='LINE:MMAP[%d]/G[%d]/1-LCFSPR' % (K, K),
    )

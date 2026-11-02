"""
QMAM: Queue Analysis using Matrix-Analytic Methods.

Native Python implementations of queue analysis algorithms for:
- MAP/MAP/1 queues
- MAP/M/c queues
- PH/PH/1 queues
- MMAP[K]/PH[K]/1 queues
- RAP/RAP/1 queues

Based on the Q-MAM library by Benny Van Houdt.
"""

import warnings

import numpy as np
from numpy.typing import NDArray
from typing import Dict, List, Optional, Tuple, NamedTuple
import scipy.linalg as la
from dataclasses import dataclass

from ..smc import (stat, qbd_cr, qbd_fi, qbd_is, qbd_lr, qbd_ni, qbd_pi, mg1_cr, mg1_fi, mg1_is, mg1_rr, mg1_pi,
                   nsf_ght, nsf_pi, gim1_r_dual)
from ....api.io.errors import LineNumericalValueError


@dataclass
class MAPMAP1Result:
    """Result of MAP/MAP/1 queue analysis."""
    queue_length: np.ndarray  # Queue length distribution
    soj_alpha: Optional[np.ndarray]  # Sojourn time PH alpha vector
    wait_alpha: Optional[np.ndarray]  # Waiting time PH alpha vector
    S_mat: Optional[np.ndarray]  # Service time matrix


@dataclass
class MAPMAP1Options:
    """Options for MAP/MAP/1 queue analysis."""
    mode: str = "SylvesCR"
    max_num_comp: int = 1000
    verbose: int = 0


def q_ct_map_map_1(C0: np.ndarray, C1: np.ndarray, D0: np.ndarray, D1: np.ndarray,
                   options: Optional[MAPMAP1Options] = None) -> MAPMAP1Result:
    """
    Compute queue length and time distributions for a continuous-time MAP/MAP/1/FCFS queue.

    Args:
        C0: MAP arrival process matrix D0 (ma x ma)
        C1: MAP arrival process matrix D1 (ma x ma)
        D0: MAP service process matrix D0 (ms x ms)
        D1: MAP service process matrix D1 (ms x ms)
        options: Solver options

    Returns:
        MAPMAP1Result containing queue length and time distributions
    """
    if options is None:
        options = MAPMAP1Options()

    C0 = np.asarray(C0, dtype=float)
    C1 = np.asarray(C1, dtype=float)
    D0 = np.asarray(D0, dtype=float)
    D1 = np.asarray(D1, dtype=float)

    ma = C0.shape[0]
    ms = D0.shape[0]
    mtot = ma * ms

    _parse_ct_map(C0, 'C0', C1, 'C1')
    _parse_ct_map(D0, 'D0', D1, 'D1')

    # Test the load of the queue
    inv_C0 = la.inv(-C0)
    pi_A = stat(C1 @ inv_C0)
    lambda_arr = np.sum(pi_A @ C1)

    inv_D0 = la.inv(-D0)
    pi_S = stat(D1 @ inv_D0)
    mu = np.sum(pi_S @ D1)

    load = lambda_arr / mu
    if load >= 1:
        raise ValueError(f"The load {load} of the system exceeds one")

    # Compute classic QBD blocks A0, A1, A2
    eye_ma = np.eye(ma)
    eye_ms = np.eye(ms)

    Am1 = np.kron(eye_ma, D1)
    A0 = np.kron(eye_ma, D0) + np.kron(C0, eye_ms)
    A1 = np.kron(C1, eye_ms)
    B0 = np.kron(C0, eye_ms)

    # R of the QBD by the solver the Mode names (Q_CT_MAP_MAP_1.m); QBD_pi then gives the levels.
    R = _qbd_solve_r(Am1, A0, A1, options.mode)
    # QBD_pi.m loops while numit < 1+MaxNumComp; the native qbd_pi stops at numit < max_num_comp.
    stv = qbd_pi(Am1, B0, R, max_num_comp=options.max_num_comp + 1, verbose=options.verbose)
    ql = np.array([np.sum(stv[i * mtot:(i + 1) * mtot]) for i in range(len(stv) // mtot)])

    # Sojourn and waiting time PH representation: T is the fixed point of T = I(x)D0 + L*kron(C1,D1),
    # with L solving L*kron(C0,I) + T*L = -I at each step.
    LM = np.kron(C1, D1)
    eye_D0 = np.kron(eye_ma, D0)
    T_old = np.zeros((mtot, mtot))
    T_new = eye_D0.copy()
    if 'Direct' in options.mode:
        C0_eye = np.kron(C0, eye_ms)
        while np.max(np.abs(T_old - T_new)) > 1e-10:
            T_old = T_new
            L = _sylvest_direct(T_new, C0_eye)
            T_new = eye_D0 + L @ LM
    else:
        U, Tr = _schur_complex(C0)
        U = np.kron(U, eye_ms)
        Tr = np.kron(Tr, eye_ms)
        while np.max(np.abs(T_old - T_new)) > 1e-10:
            T_old = T_new
            L = q_sylvest(U, Tr, T_new)
            T_new = eye_D0 + L @ LM

    theta_tot = np.kron(pi_A @ C1, pi_S / mu) / load
    nonz = np.where(theta_tot > 0)[0]
    theta_red = theta_tot[nonz]
    T_red = T_new[np.ix_(nonz, nonz)]
    S_mat = np.diag(1.0 / theta_red) @ T_red.T @ np.diag(theta_red)

    soj_alpha = (load * theta_tot * np.kron(np.ones(ma), np.sum(D1, axis=1)) / lambda_arr)[nonz]
    wait_alpha = (load * theta_tot * (L @ np.kron(np.sum(C1, axis=1), np.sum(D1, axis=1))) / lambda_arr)[nonz]

    return MAPMAP1Result(ql, soj_alpha, wait_alpha, S_mat)


_TOL = 1e-14


def _parse_ct_map(C, C_name, D, D_name):
    """Input checks of Q_CT_MAP_ParsePara.m for a continuous-time MAP (C, D)."""
    C = np.asarray(C)
    D = np.asarray(D)
    if not (np.isrealobj(C) and np.isrealobj(D)):
        raise ValueError(f"{C_name} and {D_name} have to be real matrices")
    if C.ndim != 2 or C.shape[0] != C.shape[1]:
        raise ValueError(f"{C_name} is not a square matrix")
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"{D_name} is not a square matrix")
    if C.shape[0] != D.shape[0]:
        raise ValueError(f"The matrices {C_name} and {D_name} do not have the same dimension")
    if np.max(np.diag(C)) > -_TOL:
        raise ValueError(f"Some diagonal entries of matrix {C_name} are not negative")
    if np.min(C - np.diag(np.diag(C))) < -_TOL:
        raise ValueError(f"Some off-diagonal entries of matrix {C_name} are negative")
    if np.min(D) < -_TOL:
        raise ValueError(f"The matrix {D_name} contains negative data")
    # relative to each row's own rate, as Q_CT_MAP_ParsePara.m: an absolute 1e-14 rejects a valid MAP with rates in the hundreds
    row_scale = np.maximum(1.0, np.abs(np.diag(C)))
    if np.max(np.abs(np.sum(C + D, axis=1)) / row_scale) > _TOL:
        raise ValueError(f"The matrix {C_name}+{D_name} must have zero row sum")


def _parse_ct_ph(alpha, alpha_name, A, A_name):
    """Input checks of Q_CT_PH_ParsePara.m for a continuous-time PH (alpha, A); alpha is a 1 x m row."""
    alpha = np.asarray(alpha)
    A = np.asarray(A)
    if not (np.isrealobj(alpha) and np.isrealobj(A)):
        raise ValueError(f"{alpha_name} and {A_name} have to be real")
    if alpha.ndim != 2 or alpha.shape[0] != 1:
        raise ValueError(f"{alpha_name} is not a row vector")
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"{A_name} is not a square matrix")
    if alpha.shape[1] != A.shape[0]:
        raise ValueError(f"The vector {alpha_name} and the matrix {A_name} do not have the same number of columns")
    if np.min(alpha) < -_TOL:
        raise ValueError(f"The vector {alpha_name} contains negative data")
    if np.max(np.diag(A)) > -_TOL:
        raise ValueError(f"Some diagonal entries of matrix {A_name} are not negative")
    if np.min(A - np.diag(np.diag(A))) < -_TOL:
        raise ValueError(f"Some off-diagonal entries of matrix {A_name} are negative")
    if np.sum(alpha) > 1 + _TOL:
        raise ValueError(f"The vector {alpha_name} has to be (sub)stochastic")
    if np.max(np.sum(A, axis=1)) > _TOL:
        raise ValueError(f"The matrix {A_name} must have negative row sum")


def _parse_ct_mmapk(D0, D):
    """Input checks of Q_CT_MMAPK_ParsePara.m for an MMAP[K] (D0, D{1..K})."""
    if not np.isrealobj(D0) or any(not np.isrealobj(Dk) for Dk in D):
        raise ValueError("D0 and D_k have to be real matrices")
    if D0.ndim != 2 or D0.shape[0] != D0.shape[1]:
        raise ValueError("D0 is not a square matrix")
    for i, Dk in enumerate(D, start=1):
        if Dk.ndim != 2 or Dk.shape[0] != Dk.shape[1]:
            raise ValueError(f"D_{i} is not a square matrix")
        if Dk.shape[0] != D0.shape[0]:
            raise ValueError(f"The matrices D0 and D_{i} do not have the same dimension")
    if np.max(np.diag(D0)) > _TOL:
        raise ValueError("Some diagonal entries of the matrix D0 are not negative")
    if np.min(D0 - np.diag(np.diag(D0))) < -_TOL:
        raise ValueError("Some off-diagonal entries of the matrix D0 are negative")
    for i, Dk in enumerate(D, start=1):
        if np.min(Dk) < -_TOL:
            raise ValueError(f"The matrix D_{i} contains negative data")
    rs = np.sum(D0 + sum(D), axis=1)
    if np.max(rs) > _TOL or np.min(rs) < -_TOL:
        raise ValueError("The matrix D0+D_1+...+D_K must have zero row sum")


def _parse_rap(C, C_name, D, D_name):
    """Input checks of Q_RAP_ParsePara.m: RAP(C, D) with a valid stationary (joint) inter-event density."""
    C = np.asarray(C)
    D = np.asarray(D)
    if not (np.isrealobj(C) and np.isrealobj(D)):
        raise ValueError(f"{C_name} and {D_name} have to be real matrices")
    if C.ndim != 2 or C.shape[0] != C.shape[1]:
        raise ValueError(f"{C_name} is not a square matrix")
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"{D_name} is not a square matrix")
    if C.shape[0] != D.shape[0]:
        raise ValueError(f"The matrices {C_name} and {D_name} do not have the same dimension")
    rs = np.sum(C + D, axis=1)
    if np.max(rs) > _TOL or np.min(rs) < -_TOL:
        raise ValueError(f"The matrix {C_name}+{D_name} must have zero row sum")
    if np.max(np.real(la.eigvals(C))) > -_TOL:
        raise ValueError(f"The dominant eigenvalue of the matrix {C_name} must have negative real part")
    dom = np.max(np.real(la.eigvals(C + D)))
    if dom > _TOL or dom < -_TOL:
        raise ValueError(f"The dominant eigenvalue of the matrix {C_name}+{D_name} must have zero real part")

    m = C.shape[0]
    e = np.ones(m)
    invC = la.inv(C)
    P = -invC @ D
    pi = stat(P)
    m1 = -pi @ invC @ e
    if m1 < -_TOL:
        raise ValueError("The first moment of the stationary inter-event distribution of the RAP must be non-negative")
    m2 = 2 * pi @ invC @ invC @ e
    if m2 < -_TOL:
        raise ValueError("The second moment of the stationary inter-event distribution of the RAP must be non-negative")
    var = m2 - m1 ** 2
    if var < -_TOL:
        raise ValueError(f"The variance of the stationary inter-event distribution of the RAP({C_name},{D_name}) "
                         "must be non-negative")
    m11 = pi @ invC @ P @ invC @ e
    if m11 < -_TOL:
        raise ValueError(f"The first joint moment of two succesive inter-events of the stationary "
                         f"RAP({C_name},{D_name}) must be non-negative")

    # Non-negative stationary inter-event density on 200 points up to its 1e-6 quantile.
    stdev = np.sqrt(var)
    lim_sup = m1 + 10 * stdev
    while pi @ la.expm(C * lim_sup) @ e > 1e-6:
        lim_sup = lim_sup + stdev
    num_points = 200
    for x in range(1, num_points + 1):
        if -pi @ la.expm(C * x / num_points * lim_sup) @ C @ e < -_TOL:
            raise ValueError(f"The stationaty inter-event density function of the RAP({C_name},{D_name}) is negative")

    # Non-negative joint density of two successive inter-events on a 100 x 100 grid.
    lim_sup = m1 + 5 * stdev
    while pi @ la.expm(C * lim_sup) @ D @ la.expm(C * lim_sup) @ e > 1e-6:
        lim_sup = lim_sup + stdev
    num_points = 100
    left = [pi @ la.expm(C * x / num_points * lim_sup) @ D for x in range(1, num_points + 1)]
    right = [la.expm(C * y / num_points * lim_sup) @ D @ e for y in range(1, num_points + 1)]
    joint = np.array(left) @ np.array(right).T
    if np.min(joint) < -_TOL:
        raise ValueError(f"The stationary joint inter-event density function of the RAP({C_name},{D_name}) is negative")


def _qbd_solve_r(Am1, A0, A1, mode, rap_comp=False, opts=None):
    """R of the QBD with down/local/up blocks (Am1, A0, A1), by the solver the QMAM Mode names.

    QMAM dispatches FI, LR, IS, NI in that order and falls back to CR. LR has no RAP variant, so LR with RAP
    components is refused by name. opts maps a solver name ('CR', 'LR', ...) to the keyword options of OptQBD_<name>.
    """
    opts = opts or {}
    solvers = {'FI': qbd_fi, 'IS': qbd_is, 'NI': qbd_ni}
    for name in ('FI', 'LR', 'IS', 'NI'):
        if name in mode:
            if name in solvers:
                return solvers[name](Am1, A0, A1, rap_comp=rap_comp, **(opts.get(name) or {}))['R']
            if not rap_comp:
                return qbd_lr(Am1, A0, A1, **(opts.get('LR') or {}))['R']
            raise ValueError(f"Mode '{mode}' selects QBD_{name}{' with RAP components' if rap_comp else ''}, "
                             "which has no native Python port; use a CR mode")
    return qbd_cr(Am1, A0, A1, rap_comp=rap_comp, **(opts.get('CR') or {}))['R']


def _schur_complex(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Complex Schur form A = U*T*U' (MATLAB schur(A,'complex')); returns (U, T)."""
    T, U = la.schur(np.asarray(A, dtype=float), output='complex')
    return U, T


def _sylvest_hess(V, NBAR, U, T, Cn):
    """Solve B*X + X*kron(A,I) = -Cn given B = V*NBAR*V' (Hessenberg) and kron(A,I) = U*T*U' (Schur)."""
    F = -V.conj().T @ Cn @ U
    n = F.shape[1]
    eye_n = np.eye(NBAR.shape[0])
    Y = np.zeros((NBAR.shape[0], n), dtype=complex)
    for k in range(n):
        temp = F[:, k] - Y[:, :k] @ T[:k, k]
        Y[:, k] = la.solve(NBAR + eye_n * T[k, k], temp)
    return np.real(V @ Y @ U.conj().T)


def q_sylvest(U: np.ndarray, T: np.ndarray, B: np.ndarray) -> np.ndarray:
    """
    Solve X*kron(A,I) + B*X = -I, port of Q_Sylvest.m.

    Uses a Hessenberg decomposition of B and the Schur form kron(A,I) = U*T*U' (U unitary, T upper
    triangular, as returned by MATLAB schur(.,'complex')).

    Args:
        U: Unitary Schur factor of kron(A,I)
        T: Upper-triangular Schur factor of kron(A,I)
        B: Square matrix B

    Returns:
        Real solution matrix X
    """
    B = np.asarray(B, dtype=float)
    NBAR, V = la.hessenberg(B, calc_q=True)
    return _sylvest_hess(V, NBAR, np.asarray(U), np.asarray(T), np.eye(B.shape[0]))


def _sylvest_direct(Tcur, K):
    """'Direct' QMAM mode: solve L*K + Tcur*L = -I as one linear system of size n^2, as the MATLAB code does."""
    n = Tcur.shape[0]
    M = np.kron(Tcur.T, np.eye(n)) + np.kron(np.eye(n), K)
    vec_eye = np.eye(n).reshape(-1, order='F')
    Lrow = la.solve(M.T, -vec_eye)
    return Lrow.reshape((n, n), order='F').T


@dataclass
class MAPMcResult:
    """Result of MAP/M/c queue analysis (Q_CT_MAP_M_C.m)."""
    queue_length: np.ndarray  # ql(i) = Prob[(i-1) customers in the system]
    wait_alpha: np.ndarray  # Waiting time PH alpha vector (defective, mass 1-P[wait=0])
    S_mat: np.ndarray  # Waiting time PH generator
    mean_L: float = float('nan')  # Mean number in system, geometric tail summed in closed form (meanQ.L)
    mean_Lq: float = float('nan')  # Mean number in queue, closed form (meanQ.Lq)


def q_ct_map_m_c(D0: np.ndarray, D1: np.ndarray, mu: float, c: int, mode: str = 'SylvesCR',
                 max_num_comp: int = 1000, verbose: int = 0) -> MAPMcResult:
    """
    Queue length and waiting time distributions of a continuous-time MAP/M/c/FCFS queue, port of Q_CT_MAP_M_C.m.

    Args:
        D0: MAP arrival process matrix D0 (m x m)
        D1: MAP arrival process matrix D1 (m x m)
        mu: Service rate of each server
        c: Number of servers
        mode: 'Sylves'/'Direct' for the T iteration, optionally followed by the QBD solver ('CR', 'LR')
        max_num_comp: Maximum number of components of the queue length vector
        verbose: Print the accumulated mass every verbose levels (0 = never)

    Returns:
        MAPMcResult with the queue length distribution, the PH waiting time (wait_alpha, S_mat) and the
        closed-form means (mean_L, mean_Lq), free of the max_num_comp truncation of the queue length vector
    """
    D0 = np.asarray(D0, dtype=float)
    D1 = np.asarray(D1, dtype=float)
    if not np.isscalar(mu) or not np.isreal(mu):
        raise ValueError("the service rate mu has to be real")
    if not np.isscalar(c) or not np.isreal(c):
        raise ValueError("the number of servers c has to be real")
    if np.ceil(c) - np.floor(c) > 0:
        raise ValueError("the number of servers c has to be an integer")
    if mu < 10e-14:
        raise ValueError("the service rate mu has to be strictly positive")
    if c < 10e-14:
        raise ValueError("the number of servers c has to be strictly positive")
    c = int(c)
    mu = float(mu)
    _parse_ct_map(D0, 'D0', D1, 'D1')

    pi_a = stat(D1 @ la.inv(-D0))
    lambda_arr = np.sum(pi_a @ D1)
    load = lambda_arr / (mu * c)
    if load >= 1:
        # LINE:numerical:Instability as the JAR raises it; the ValueError base keeps old except-ValueError callers
        raise LineNumericalValueError(f"The load {load} of the system exceeds one",
                                      error_id='LINE:numerical:Instability')

    m = D0.shape[1]
    I = np.eye(m)
    A0 = c * mu * I
    A1 = D0 - c * mu * I
    A2 = D1
    R = _qbd_solve_r(A0, A1, A2, mode)

    piGJL = np.zeros(c * m)
    if c > 1:
        invC = [la.inv(-D0)]
        for i in range(2, c):
            invC.append(la.inv(-D0 + (i - 1) * mu * I - (i - 1) * mu * invC[i - 2] @ D1))
        piGJL[(c - 1) * m:] = stat(D0 - (c - 1) * mu * I + R @ A0 + (c - 1) * mu * invC[c - 2] @ D1 + I)
        for i in range(c - 1, 0, -1):
            piGJL[(i - 1) * m:i * m] = piGJL[i * m:(i + 1) * m] * i * mu @ invC[i - 1]
    else:
        piGJL[:m] = stat(D0 + R @ A0 + I)
    K = np.sum(piGJL[:(c - 1) * m]) + piGJL[(c - 1) * m:] @ np.sum(la.inv(I - R), axis=1)
    piGJL = piGJL / K

    piC1 = [piGJL[(c - 1) * m:]]
    sumpi = np.sum(piGJL)
    numit = 1
    while sumpi < 1 - 1e-10 and numit < 1 + max_num_comp - c:
        piC1.append(piC1[-1] @ R)
        numit += 1
        sumpi += np.sum(piC1[-1])
        if verbose > 0 and numit % verbose == 0:
            print(f"Accumulated mass after {numit} iterations: {sumpi}")
    qlC = np.array([np.sum(p) for p in piC1])
    piT = np.concatenate([piGJL[:(c - 1) * m]] + piC1)
    ql = np.concatenate([[np.sum(piGJL[(i - 1) * m:i * m]) for i in range(1, c)], qlC])

    # Mean number in system and in queue, summed in closed form over the geometric tail
    pi_cm1 = piGJL[(c - 1) * m:]
    ImRi = la.inv(I - R)
    mean_L = float(sum((i - 1) * np.sum(piGJL[(i - 1) * m:i * m]) for i in range(1, c))
                   + pi_cm1 @ ((c - 1) * ImRi + R @ ImRi @ ImRi) @ np.ones(m))
    mean_Lq = float(pi_cm1 @ R @ R @ ImRi @ ImRi @ np.ones(m))

    # a) probability of not waiting and the arrival-phase vector at the start of a wait
    sD1 = np.sum(D1, axis=1)
    prob_zero = np.sum(piGJL[:c * m].reshape(c, m) @ sD1) / np.sum(piT.reshape(-1, m) @ sD1)
    temp = piGJL[(c - 1) * m:] @ la.inv(I - R) @ D1
    alpha_vec = temp / np.sum(temp)

    # b) PH representation of the waiting time
    T_old = np.zeros((m, m))
    T_new = -A0
    if 'Direct' in mode:
        while np.max(np.abs(T_old - T_new)) > 1e-10:
            T_old = T_new
            L = _sylvest_direct(T_new, D0)
            T_new = -A0 + L @ D1 * mu * c
    else:
        U, Tr = _schur_complex(D0)
        while np.max(np.abs(T_old - T_new)) > 1e-10:
            T_old = T_new
            L = q_sylvest(U, Tr, T_new)
            T_new = -A0 + L @ D1 * mu * c

    nonz = np.where(alpha_vec > 0)[0]
    theta_red = alpha_vec[nonz]
    T_red = T_new[np.ix_(nonz, nonz)]
    S_mat = np.diag(1.0 / theta_red) @ T_red.T @ np.diag(theta_red)
    # MATLAB forms these on the full vectors and then keeps nonz; zero entries of alpha drop out of both.
    rho_vec = np.sum(T_red + A0[np.ix_(nonz, nonz)], axis=1)
    wait_alpha = theta_red * rho_vec / (theta_red @ rho_vec)
    wait_alpha = (1 - prob_zero) * wait_alpha
    return MAPMcResult(ql, wait_alpha, S_mat, mean_L, mean_Lq)


@dataclass
class PHPH1Result:
    """Result of PH/PH/1 queue analysis (Q_CT_PH_PH_1.m)."""
    queue_length: np.ndarray  # ql(i) = Prob[(i-1) customers in the system]
    wait_alpha: np.ndarray  # Waiting time PH alpha vector
    wait_T: np.ndarray  # Waiting time PH generator


def q_ct_ph_ph_1(alpha: np.ndarray, T: np.ndarray, beta: np.ndarray, S: np.ndarray,
                 max_num_comp: int = 1000, verbose: int = 0) -> PHPH1Result:
    """
    Queue length and waiting time distributions of a continuous-time PH/PH/1/FCFS queue, port of Q_CT_PH_PH_1.m.

    Args:
        alpha: Inter-arrival PH initial vector (1 x ma)
        T: Inter-arrival PH sub-generator (ma x ma)
        beta: Service PH initial vector (1 x ms)
        S: Service PH sub-generator (ms x ms)
        max_num_comp: Maximum number of components of the queue length vector
        verbose: Print the convergence check (1) or the accumulated mass every verbose levels

    Returns:
        PHPH1Result with the queue length distribution and the PH waiting time (wait_alpha, wait_T)
    """
    alpha = np.atleast_2d(np.asarray(alpha, dtype=float))
    T = np.asarray(T, dtype=float)
    beta = np.atleast_2d(np.asarray(beta, dtype=float))
    S = np.asarray(S, dtype=float)
    _parse_ct_ph(alpha, 'alpha', T, 'T')
    _parse_ct_ph(beta, 'beta', S, 'S')

    ma = alpha.shape[1]
    ms = beta.shape[1]
    e_a = np.ones((ma, 1))
    e_s = np.ones((ms, 1))
    I_a = np.eye(ma)
    I_s = np.eye(ms)
    t = -T @ e_a
    avgt = (alpha @ la.inv(-T) @ e_a).item()
    s = -S @ e_s
    avgs = (beta @ la.inv(-S) @ e_s).item()
    rho = avgs / avgt
    if rho >= 1:
        raise ValueError(f"The load {rho} of the system exceeds one")

    A0 = np.kron(t @ alpha, I_s)
    A1 = np.kron(T, I_s) + np.kron(I_a, S)

    # Latouche-Ramaswami reduced blocks
    invmA1 = la.inv(-A1)
    A0pp = np.kron(alpha, I_s) @ invmA1 @ np.kron(t, I_s)
    A0mp = np.kron(I_a, beta) @ invmA1 @ np.kron(t, I_s)
    A2pm = np.kron(alpha, I_s) @ invmA1 @ np.kron(I_a, s)
    A2mm = np.kron(I_a, beta) @ invmA1 @ np.kron(I_a, s)
    A0n = np.block([[A0pp, np.zeros((ms, ma))], [A0mp, np.zeros((ma, ma))]])
    A2n = np.block([[np.zeros((ms, ms)), A2pm], [np.zeros((ma, ms)), A2mm]])

    # Gamma, the NE corner of G, by cyclic reduction
    itB0 = A0n
    itB2 = A2n
    Gamma = itB2[:ms, ms:].copy()
    itT = itB0
    check = 1.0
    numit = 1
    eye_n = np.eye(ma + ms)
    while check > 10e-14:
        itA1 = itB0 @ itB2 + itB2 @ itB0
        inv_n = la.inv(eye_n - itA1)
        itB0 = inv_n @ itB0 @ itB0
        itB2 = inv_n @ itB2 @ itB2
        tmp = itT @ itB2
        Gamma = Gamma + tmp[:ms, ms:]
        itT = itT @ itB0
        check = la.norm(e_s - Gamma @ e_a)
        numit += 1
        if verbose == 1:
            print(f"Check after {numit} iterations: {check}")

    Gm = la.inv(I_a - A0mp @ Gamma) @ A2mm
    R_Gam = A0pp @ la.inv(I_s - Gamma @ A0mp)

    Gstar = invmA1 @ np.kron(I_a, s @ beta) + invmA1 @ np.kron(t, I_s) @ Gamma @ Gm @ np.kron(I_a, beta)
    Rstar = A0 @ la.inv(-A1 - A0 @ Gstar)

    v = beta @ Gamma @ la.inv(-T)
    pi_rows = [np.kron((1 - rho) / (v @ e_a).item() * v, beta).flatten()]
    sumpi = np.sum(pi_rows[0])
    numit = 1
    while sumpi < 1 - 1e-10 and numit < 1 + max_num_comp:
        pi_rows.append(pi_rows[-1] @ Rstar)
        numit += 1
        sumpi += np.sum(pi_rows[-1])
        if verbose > 0 and numit % verbose == 0:
            print(f"Accumulated mass after {numit} iterations: {sumpi}")
    ql = np.array([np.sum(p) for p in pi_rows])
    if numit == 1 + max_num_comp:
        warnings.warn(f"Maximum Number of Components {numit - 1} reached")

    invS = la.inv(S)
    sigtilde = (beta @ invS) / (beta @ invS @ e_s).item()
    Delta = np.diag(sigtilde.flatten())
    invDelta = np.diag(1.0 / sigtilde.flatten())
    wait_T = invDelta @ (S + R_Gam @ s @ beta).T @ Delta
    theta = (-beta @ invS @ e_s).item() * s.T @ Delta
    Dm = invDelta @ R_Gam.T @ Delta
    p_wait = 1 - np.sum(beta) / (beta @ la.inv(I_s - R_Gam) @ e_s).item()
    wait_alpha = (p_wait / (theta @ Dm @ e_s).item() * (theta @ Dm)).flatten()
    return PHPH1Result(ql, wait_alpha, wait_T)


@dataclass
class MMAPKPHK1Result:
    """Result of MMAP[K]/PH[K]/1 queue analysis (Q_CT_MMAPK_PHK_1.m)."""
    ql_per_type: List[np.ndarray]  # ql_per_type[k][i] = Prob[i type-k customers in the system]
    ql_total: np.ndarray  # ql_total[i] = Prob[i customers in the system]
    soj_alpha: List[np.ndarray]  # K per-type sojourn time PH alpha vectors, then the overall one
    wait_alpha: List[np.ndarray]  # K per-type waiting time PH alpha vectors, then the overall one
    S_mat: np.ndarray  # PH generator shared by all the sojourn and waiting time representations


def q_ct_mmapk_phk_1(D0: np.ndarray, D: List[np.ndarray], alpha: List[np.ndarray], S: List[np.ndarray],
                     mode: str = 'Sylves', max_num_comp: int = 1000, verbose: int = 0) -> MMAPKPHK1Result:
    """
    Per-type and overall queue length, sojourn and waiting time of a continuous-time MMAP[K]/PH[K]/1/FCFS queue,
    port of Q_CT_MMAPK_PHK_1.m.

    Args:
        D0: MMAP[K] hidden-transition matrix (m x m)
        D: List of the K marked matrices D_k (m x m)
        alpha: List of the K service PH initial vectors (1 x m_k)
        S: List of the K service PH sub-generators (m_k x m_k)
        mode: 'Sylves' (Hessenberg-Schur Sylvester solves) or 'Direct' (Kronecker linear systems)
        max_num_comp: Maximum number of components of the queue length vectors
        verbose: Unused, kept for the QMAM option set

    Returns:
        MMAPKPHK1Result
    """
    D0 = np.asarray(D0, dtype=float)
    D = [np.asarray(Dk, dtype=float) for Dk in D]
    alpha = [np.atleast_2d(np.asarray(a, dtype=float)) for a in alpha]
    S = [np.asarray(Sk, dtype=float) for Sk in S]
    K = len(alpha)
    _parse_ct_mmapk(D0, D)
    for i in range(K):
        _parse_ct_ph(alpha[i], f"alpha_{i + 1}", S[i], f"S_{i + 1}")
    if mode not in ('Direct', 'Sylves'):
        raise ValueError(f"Mode '{mode}' not allowed: use 'Direct' or 'Sylves'")

    m = D0.shape[0]
    smk = np.zeros(K + 1, dtype=int)
    for i in range(K):
        smk[i + 1] = smk[i] + alpha[i].shape[1]
    mser = int(smk[K])
    mtot = mser * m
    I_m = np.eye(m)
    I_ser = np.eye(mser)

    Dsum = D0 + sum(D)
    pi = stat(I_m - Dsum / np.max(-np.diag(Dsum)))
    lambda_arr = np.sum(pi @ (Dsum - D0))
    lambdas = np.array([np.sum(pi @ D[i]) for i in range(K)])
    beta = []
    mus = np.zeros(K)
    for i in range(K):
        temp = S[i] - np.sum(S[i], axis=1, keepdims=True) @ alpha[i]
        if S[i].shape[0] > 1:
            beta.append(stat(np.eye(S[i].shape[0]) - temp / np.max(-np.diag(temp))))
        else:
            beta.append(np.ones(1))
        mus[i] = -beta[i] @ np.sum(S[i], axis=1)
    load = lambdas @ (1.0 / mus)
    if load >= 1:
        raise ValueError(f"The load {load} of the system exceeds one")

    def pad(vec, i):
        out = np.zeros(mser)
        out[smk[i]:smk[i + 1]] = np.asarray(vec).flatten()
        return out

    Tser = np.zeros((mser, mser))
    tser = np.zeros(mser)
    for i in range(K):
        Tser[smk[i]:smk[i + 1], smk[i]:smk[i + 1]] = S[i]
        tser[smk[i]:smk[i + 1]] = -np.sum(S[i], axis=1)
    LM = np.zeros((mtot, mtot))
    for i in range(K):
        LM = LM + np.kron(D[i], np.outer(tser, pad(alpha[i], i)))

    # T is the fixed point of T = I(x)Tser + L*LM, with L solving L*kron(D0,I) + T*L = -I.
    T_old = np.zeros((mtot, mtot))
    eye_Tser = np.kron(I_m, Tser)
    D0_eye = np.kron(D0, I_ser)
    T_new = eye_Tser.copy()
    if mode == 'Direct':
        while np.max(np.abs(T_old - T_new)) > 1e-10:
            T_old = T_new
            L = _sylvest_direct(T_new, D0_eye)
            T_new = eye_Tser + L @ LM
    else:
        U, Tr = _schur_complex(D0)
        U = np.kron(U, I_ser)
        Tr = np.kron(Tr, I_ser)
        while np.max(np.abs(T_old - T_new)) > 1e-10:
            T_old = T_new
            L = q_sylvest(U, Tr, T_new)
            T_new = eye_Tser + L @ LM

    theta_tot = np.zeros(mtot)
    for i in range(K):
        theta_tot = theta_tot + np.kron(pi @ D[i], pad(beta[i], i) / mus[i])
    theta_tot = theta_tot / load
    nonz = np.where(theta_tot > 0)[0]
    theta_red = theta_tot[nonz]
    T_red = T_new[np.ix_(nonz, nonz)]
    S_mat = np.diag(1.0 / theta_red) @ T_red.T @ np.diag(theta_red)

    ones_m = np.ones(m)
    soj_alpha = []
    for i in range(K):
        temp = np.zeros(mser)
        temp[smk[i]:smk[i + 1]] = tser[smk[i]:smk[i + 1]]
        soj_alpha.append((load * theta_tot * np.kron(ones_m, temp) / lambdas[i])[nonz])
    soj_alpha.append((load * theta_tot * np.kron(ones_m, tser) / lambda_arr)[nonz])
    wait_alpha = []
    for i in range(K):
        wait_alpha.append((load * theta_tot * (L @ np.kron(np.sum(D[i], axis=1), tser)) / lambdas[i])[nonz])
    wait_alpha.append((load * theta_tot * (L @ np.kron(np.sum(Dsum - D0, axis=1), tser)) / lambda_arr)[nonz])

    # Overall queue length: ql(n+1) = -load*theta*L_n*e, with L_n solving L_n*kron(D0,I) + T*L_n = -C_n.
    NBAR, V = la.hessenberg(T_new, calc_q=True)
    U, Tr = _schur_complex(D0)
    U = np.kron(U, I_ser)
    Tr = np.kron(Tr, I_ser)
    arr_eye = np.kron(Dsum - D0, I_ser)
    n = 1
    Cn = T_new
    ql_total = [1 - load]
    while sum(ql_total) < 1 - 1e-10 and n < 1 + max_num_comp:
        Ln = _sylvest_hess(V, NBAR, U, Tr, Cn)
        Cn = Ln @ arr_eye
        ql_total.append(-load * theta_tot @ np.sum(Ln, axis=1))
        n += 1
    if n == 1 + max_num_comp:
        warnings.warn(f"Maximum Number of Components {n - 1} reached")

    # Per-type queue length, with the other types' arrivals moved into the hidden matrix.
    ql_per_type = []
    for i in range(K):
        ek = np.zeros(mser)
        ek[smk[i]:smk[i + 1]] = 1.0
        ek = np.kron(ones_m, ek)
        nek = np.ones(mtot) - ek
        U, Tr = _schur_complex(Dsum - D[i])
        U = np.kron(U, I_ser)
        Tr = np.kron(Tr, I_ser)
        Di_eye = np.kron(D[i], I_ser)
        qli = [1 - load]
        n = 1
        Cn = T_new
        while sum(qli) < 1 - 1e-10 and n < 1 + max_num_comp:
            Ln = _sylvest_hess(V, NBAR, U, Tr, Cn)
            Cn = Ln @ Di_eye
            qli[n - 1] = qli[n - 1] - load * theta_tot @ Ln @ nek
            qli.append(-load * theta_tot @ Ln @ ek)
            n += 1
        if n == 1 + max_num_comp:
            warnings.warn(f"Maximum Number of Components {n - 1} reached")
        ql_per_type.append(np.array(qli))

    return MMAPKPHK1Result(ql_per_type, np.array(ql_total), soj_alpha, wait_alpha, S_mat)


def q_rap_rap_1(C0: np.ndarray, C1: np.ndarray, D0: np.ndarray, D1: np.ndarray, mode: str = 'CR',
                max_num_comp: int = 50, verbose: int = 0) -> np.ndarray:
    """
    Queue length distribution of a RAP(C0,C1)/RAP(D0,D1)/1/FCFS queue, port of Q_RAP_RAP_1.m.

    Args:
        C0, C1: Arrival RAP matrices (mA x mA)
        D0, D1: Service RAP matrices (mS x mS)
        mode: QBD solver for R ('CR'; FI, IS, NI and LR with RAP components have no native port)
        max_num_comp: Maximum number of components of the queue length vector (QMAM default 50)
        verbose: Print the accumulated mass every verbose levels (0 = never)

    Returns:
        ql with ql[i] = Prob[i customers in the system]
    """
    C0 = np.asarray(C0, dtype=float)
    C1 = np.asarray(C1, dtype=float)
    D0 = np.asarray(D0, dtype=float)
    D1 = np.asarray(D1, dtype=float)
    _parse_rap(C0, 'C0', C1, 'C1')
    _parse_rap(D0, 'D0', D1, 'D1')
    mA = C0.shape[0]
    mS = D0.shape[0]

    pi_a = stat(C0 + C1 + np.eye(mA))
    pi_s = stat(D0 + D1 + np.eye(mS))
    lambda_arr = np.sum(pi_a @ C1)
    mu = np.sum(pi_s @ D1)
    load = lambda_arr / mu
    if load >= 1:
        raise ValueError(f"The load {load} of the system exceeds one")

    A0 = np.kron(np.eye(mA), D1)
    A1 = np.kron(C0, np.eye(mS)) + np.kron(np.eye(mA), D0)
    A2 = np.kron(C1, np.eye(mS))
    B0 = A0
    B1 = np.kron(C0, np.eye(mS))
    R = _qbd_solve_r(A0, A1, A2, mode, rap_comp=True)
    # QBD_pi.m loops while numit < 1+MaxNumComp; the native qbd_pi stops at numit < max_num_comp.
    pi = qbd_pi(B0, B1, R, max_num_comp=max_num_comp + 1, verbose=verbose, rap_comp=True)
    mtot = mA * mS
    return np.array([np.sum(pi[i * mtot:(i + 1) * mtot]) for i in range(len(pi) // mtot)])


def mm1_queue(lambda_arr: float, mu: float, max_level: int = 100) -> np.ndarray:
    """
    Compute queue length distribution for an M/M/1 queue.

    Args:
        lambda_arr: Arrival rate
        mu: Service rate
        max_level: Maximum queue length to compute

    Returns:
        Queue length distribution
    """
    rho = lambda_arr / mu
    if rho >= 1:
        raise ValueError(f"Load {rho} exceeds 1")

    # Geometric distribution
    ql = np.zeros(max_level)
    for k in range(max_level):
        ql[k] = (1 - rho) * (rho ** k)

    return ql


def mmk_queue(lambda_arr: float, mu: float, k: int, max_level: int = 100) -> np.ndarray:
    """
    Compute queue length distribution for an M/M/k queue.

    Args:
        lambda_arr: Arrival rate
        mu: Service rate per server
        k: Number of servers
        max_level: Maximum queue length to compute

    Returns:
        Queue length distribution
    """
    rho = lambda_arr / (k * mu)
    if rho >= 1:
        raise ValueError(f"Load {rho} exceeds 1")

    a = lambda_arr / mu  # Offered load

    # Compute normalization constant
    from math import factorial
    sum1 = sum(a**n / factorial(n) for n in range(k))
    sum2 = (a**k / factorial(k)) * (1 / (1 - rho))
    C = 1 / (sum1 + sum2)

    # Queue length distribution
    ql = np.zeros(max_level)

    for n in range(min(k, max_level)):
        ql[n] = C * (a**n) / factorial(n)

    for n in range(k, max_level):
        ql[n] = C * (a**k / factorial(k)) * (rho ** (n - k))

    return ql


# ========== Option handling shared by the drivers (Q_ParseOptPara.m, Q_CheckUnusedPara*.m) ==========

def _opt_mode(fname, mode, allowed, default):
    """A Mode outside the allowed values is ignored with a warning, keeping the default, as Q_ParseOptPara.m does."""
    if mode in allowed:
        return mode
    warnings.warn(f"{fname}: Property value '{mode}' of 'Mode' not allowed and ignored")
    return default


def _check_unused(mode, opts, family):
    """Q_CheckUnusedParaQBD.m / Q_CheckUnusedParaMG1.m: warn about the first solver options the Mode leaves unused."""
    for name, given in opts:
        if name not in mode and given:
            warnings.warn(f"Optional parameter 'Opt{family}_{name}' ignored under mode '{mode}'")
            return


def _last_above(x, tol):
    """x(1:max(find(x > tol))) of the reference: drop the trailing entries at or below tol."""
    x = np.asarray(x, dtype=float)
    idx = np.nonzero(x > tol)[0]
    return x[:idx[-1] + 1] if idx.size else x[:0]


# ========== Discrete-time input checks ==========

def _real_matrix(X, name, fname, kind='matrix'):
    X = np.asarray(X)
    if not np.issubdtype(X.dtype, np.number) or X.dtype == bool:
        raise ValueError(f"{fname}: {name} has to be numeric")
    if not np.isrealobj(X):
        raise ValueError(f"{fname}: {name} has to be a real {kind}")
    return np.asarray(X, dtype=float)


def _parse_dt_map(C, C_name, D, D_name):
    """Input checks of Q_DT_MAP_ParsePara.m for a discrete-time MAP (C, D): (C+D) stochastic, C substochastic."""
    C = _real_matrix(C, C_name, 'Q_DT_MAP_ParsePara')
    D = _real_matrix(D, D_name, 'Q_DT_MAP_ParsePara')
    if C.ndim != 2 or C.shape[0] != C.shape[1]:
        raise ValueError(f"{C_name} is not a square matrix")
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError(f"{D_name} is not a square matrix")
    if C.shape[0] != D.shape[0]:
        raise ValueError(f"The matrices {C_name} and {D_name} do not have the same dimension")
    if np.min(C) < -_TOL:
        raise ValueError(f"The matrix {C_name} contains negative data")
    if np.min(D) < -_TOL:
        raise ValueError(f"The matrix {D_name} contains negative data")
    if np.max(np.sum(C, axis=1)) > 1 + _TOL:
        raise ValueError(f"The matrix {C_name} has to be substochastic")
    rs = np.sum(C + D, axis=1)
    if np.max(rs) > 1 + _TOL or np.min(rs) < 1 - _TOL:
        raise ValueError(f"The matrix {C_name}+{D_name} has to be stochastic")


def _parse_dt_ph(alpha, alpha_name, A, A_name):
    """Input checks of Q_DT_PH_ParsePara.m for a discrete-time PH (alpha, A); alpha is a 1 x m row."""
    alpha = _real_matrix(alpha, alpha_name, 'Q_DT_PH_ParsePara', 'vector')
    A = _real_matrix(A, A_name, 'Q_DT_PH_ParsePara')
    if alpha.ndim != 2 or alpha.shape[0] != 1:
        raise ValueError(f"{alpha_name} is not a row vector")
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"{A_name} is not a square matrix")
    if alpha.shape[1] != A.shape[0]:
        raise ValueError(f"The vector {alpha_name} and the matrix {A_name} do not have the same number of columns")
    if np.min(alpha) < -_TOL:
        raise ValueError(f"The vector {alpha_name} contains negative data")
    if np.min(A) < -_TOL:
        raise ValueError(f"The matrix {A_name} contains negative data")
    if np.sum(alpha) > 1 + _TOL:
        raise ValueError(f"The vector {alpha_name} has to be (sub)stochastic")
    # As the reference: every row summing to one (no absorption at all) is refused, as is any row above one.
    rs = np.sum(A, axis=1)
    if np.max(rs) > 1 + _TOL or np.min(rs) > 1 - _TOL:
        raise ValueError(f"The matrix {A_name} has to be substochastic")


def _parse_dt_mmapk(D0, D0_name, D, D_name):
    """Input checks of Q_DT_MMAPK_ParsePara.m for a discrete-time MMAP[K] (D0, D{1..K})."""
    D0 = _real_matrix(D0, D0_name, 'Q_DT_MMAPK_ParsePara')
    D = [_real_matrix(Dk, f"{D_name}_{i}", 'Q_DT_MMAPK_ParsePara') for i, Dk in enumerate(D, start=1)]
    if D0.ndim != 2 or D0.shape[0] != D0.shape[1]:
        raise ValueError(f"{D0_name} is not a square matrix")
    for i, Dk in enumerate(D, start=1):
        if Dk.ndim != 2 or Dk.shape[0] != Dk.shape[1]:
            raise ValueError(f"{D_name}_{i} is not a square matrices")
    if D0.shape[0] != D[0].shape[0]:
        raise ValueError(f"The matrices {D0_name} and {D_name}_1 do not have the same dimension")
    for i in range(len(D) - 1):
        if D[i].shape[0] != D[i + 1].shape[0]:
            raise ValueError(f"The matrices {D_name}_{i + 1} and {D_name}_{i + 2} do not have the same dimension")
    if np.min(D0) < -_TOL:
        raise ValueError(f"The matrix {D0_name} contains negative data")
    for i, Dk in enumerate(D, start=1):
        if np.min(Dk) < -_TOL:
            raise ValueError(f"The matrix {D_name}_{i} contains negative data")
    if np.max(np.sum(D0, axis=1)) > 1 + _TOL:
        raise ValueError(f"The matrix {D0_name} has to be substochastic")
    rs = np.sum(D0 + sum(D), axis=1)
    if np.max(rs) > 1 + _TOL or np.min(rs) < 1 - _TOL:
        raise ValueError(f"The matrix {D0_name}+{D_name}_1+...+{D_name}_K has to be stochastic")


def _parse_dt_smk(C, C_name, process_type):
    """Input checks of Q_DT_SMK_ParsePara.m for an SM[K]: C{k} = [C_k(1) ... C_k(tmax)], m x m*tmax.

    process_type 0 is a SERVICE process (every sum_t C_k(t) stochastic and identical across k), 1 an ARRIVAL
    process (sum over k and t of C_k(t) stochastic).
    """
    C = [_real_matrix(Ck, f"{C_name}_{i}", 'Q_DT_SMK_ParsePara') for i, Ck in enumerate(C, start=1)]
    for i, Ck in enumerate(C, start=1):
        if Ck.ndim != 2 or Ck.shape[1] % Ck.shape[0] != 0:
            raise ValueError(f"{C_name}_{i} is not a set of square matrices")
    for i in range(len(C) - 1):
        if C[i].shape[0] != C[i + 1].shape[0]:
            raise ValueError(f"The matrices {C_name}_{i + 1} and {C_name}_{i + 2} do not have the same number of rows")
    for i, Ck in enumerate(C, start=1):
        if np.min(Ck) < -_TOL:
            raise ValueError(f"The matrix {C_name}_{i} contains negative data")
    m = C[0].shape[0]
    if process_type == 0:
        Csum = [sum(Ck[:, t * m:(t + 1) * m] for t in range(Ck.shape[1] // m)) for Ck in C]
        for i, Cs in enumerate(Csum, start=1):
            rs = np.sum(Cs, axis=1)
            if np.max(rs) > 1 + _TOL or np.min(rs) < 1 - _TOL:
                raise ValueError(f"The matrix {C_name}_{i}(1)+...+{C_name}_{i}({C[i - 1].shape[1] // m}) "
                                 "has to be stochastic")
        for i in range(len(C) - 1):
            if np.max(np.abs(Csum[i + 1] - Csum[i])) > _TOL:
                raise ValueError(f"The matrices {C_name}_{i + 1}(1)+... and {C_name}_{i + 2}(1)+... have to be identical")
    else:
        rs = sum(np.sum(Ck, axis=1) for Ck in C)
        if np.max(rs) > 1 + _TOL or np.min(rs) < 1 - _TOL:
            raise ValueError("The transition matrix of the embedded Markov chain of the semi-Markov process "
                             "has to be stochastic")


# ========== MAP/D/c QUEUE (continuous time) ==========

@dataclass
class MAPDcResult:
    """Result of Q_CT_MAP_D_C.m."""
    queue_length: np.ndarray  # ql(i) = Prob[(i-1) customers in the system]
    wait: np.ndarray  # W(t) on t = 0, s/NumSteps, 2s/NumSteps, ... (interleaved as the reference returns it)


def _poisson_head(rate):
    """The Poisson weights h(j) = P[j events], j >= 1, until P[0..j] reaches 1-1e-12, as Q_CT_MAP_D_C.m tabulates them."""
    h = [np.exp(-rate) * rate]
    total = h[0] + np.exp(-rate)
    j = 1
    while total < 1 - 1e-12:
        h.append(h[j - 1] * rate / (j + 1))
        j += 1
        total += h[j - 1]
    return h


def _map_counts(P0, P1, D0, t, lam, guard_poisson):
    """P(k,t), k >= 1, of a uniformized MAP: arrivals in (0,t] by the reference's Poisson-sum recursion."""
    m = P0.shape[0]
    h = _poisson_head(lam * t)
    pterms = len(h)
    Kold = [np.eye(m)]
    for _ in range(1, pterms):
        Kold.append(Kold[-1] @ P0)
    P0t = la.expm(D0 * t)
    Ptot = P0t.copy()
    Ps = []
    k = 1
    while np.min(np.sum(Ptot, axis=1)) < 1 - 1e-12:
        K = [P1 @ Kold[0]]
        if guard_poisson and k > pterms:
            htemp = float(_poisson_pmf(k, lam * t))
        else:
            htemp = h[k - 1]
        Pk = htemp * K[0]
        for j in range(2, pterms + 1):
            K.append(P0 @ K[j - 2] + P1 @ Kold[j - 1])
            htemp = htemp * lam * t / (k - 1 + j)
            Pk = Pk + htemp * K[j - 1]
        Ps.append(Pk)
        Ptot = Ptot + Pk
        Kold = K
        k += 1
    return P0t, Ps


def _poisson_pmf(k, mean):
    from scipy.stats import poisson
    return poisson.pmf(k, mean)


def q_ct_map_d_c(D0: np.ndarray, D1: np.ndarray, s: float, c: int, max_num_comp: int = 1000, verbose: int = 0,
                 opt_nsf_ght: Optional[dict] = None, num_steps: int = 1) -> MAPDcResult:
    """
    MAP/D/c/FCFS queue with deterministic service time s. Port of Q_CT_MAP_D_C.m.

    The queue embedded at multiples of s is a Non-Skip-Free M/G/1-type chain, solved by NSF_GHT and NSF_pi.

    Args:
        D0, D1: MAP arrival process (m x m)
        s: Deterministic service time
        c: Number of servers
        max_num_comp: Maximum number of components of the measures
        verbose: Print progress every verbose steps (0: never)
        opt_nsf_ght: Keyword options of nsf_ght (max_num_it, verbose, first_block_row), as OptNSF_GHT
        num_steps: Points per interval [(k-1)s, ks) at which the waiting time distribution is evaluated

    Returns:
        MAPDcResult; queue_length[i] = P[i customers in the system], wait[i] = P[waiting time <= i*s/num_steps]
    """
    if not isinstance(s, (int, float, np.integer, np.floating)) or isinstance(s, bool):
        raise ValueError("the service time s has to be numeric")
    if not isinstance(c, (int, float, np.integer, np.floating)) or isinstance(c, bool):
        raise ValueError("the number of servers c has to be numeric")
    if np.ceil(c) - np.floor(c) > 0:
        raise ValueError("the number of servers c has to be an integer")
    if s < 10e-14:
        raise ValueError("the service time s has to be strictly positive")
    if c < 10e-14:
        raise ValueError("the number of servers c has to be strictly positive")
    c = int(c)
    _parse_ct_map(D0, 'D0', D1, 'D1')
    D0 = np.asarray(D0, dtype=float)
    D1 = np.asarray(D1, dtype=float)

    m = D0.shape[1]
    lam = np.max(np.abs(np.diag(D0)))
    P0 = D0 / lam + np.eye(m)
    P1 = D1 / lam
    thetaA = stat(P0 + P1)
    lambdaA = float(thetaA @ np.sum(D1, axis=1))
    load = lambdaA * s / c
    if load >= 1 - 1e-12:
        raise ValueError(f"The load {load} of the system exceeds one")

    P0s, Ps = _map_counts(P0, P1, D0, s, lam, guard_poisson=False)
    kk = len(Ps) + 1
    A = np.zeros((m, max(c + 1, kk) * m))
    A[:, :m] = P0s
    for i in range(1, kk):
        A[:, i * m:(i + 1) * m] = Ps[i - 1]

    G = nsf_ght(A, c, **(opt_nsf_ght or {}))
    pi = nsf_pi(None, A, G, max_num_comp=max_num_comp, verbose=verbose)
    nb = pi.size // m
    ql = np.array([np.sum(pi[i * m:(i + 1) * m]) for i in range(nb)])

    # W(t) at t = 0, s, 2s, ...: a customer waits less than ks when fewer than (k+1)c are in the system.
    mc = m * c
    w = [float(np.sum(pi[:mc]))]
    wtacum = w[0]
    i = 2
    while wtacum < 1 - 1e-10 and i * mc < pi.size:
        w.append(w[-1] + float(np.sum(pi[(i - 1) * mc:i * mc])))
        wtacum = w[-1]
        i += 1
    rows = [np.array(w)]

    num_steps = int(np.floor(num_steps))
    if num_steps > 1:
        for step in range(1, num_steps):
            tau = step * s / num_steps
            P0tau, Ptau = _map_counts(P0, P1, D0, tau, lam, guard_poisson=True)
            kmax = len(Ptau)
            g = np.zeros((nb, m))
            sum_pi = pi[:m].copy()
            g[0] = la.solve(P0tau.T, sum_pi)
            i = 2
            while np.sum(g[i - 2]) < wtacum and i <= nb:
                sum_pi = sum_pi + pi[(i - 1) * m:i * m]
                kstart = max(0, i - 1 - kmax)
                sum_g = g[kstart] @ Ptau[i - 2 - kstart]
                for k in range(kstart + 2, i):
                    sum_g = sum_g + g[k - 1] @ Ptau[i - k - 1]
                g[i - 1] = la.solve(P0tau.T, sum_pi - sum_g)
                i += 1
            g[i - 1:] = thetaA
            nw = rows[0].size
            wt = np.zeros(nw)
            wt[-1] = 1.0
            wt[0] = np.sum(g[c - 1])
            for j in range(2, nw):
                wt[j - 1] = np.sum(g[j * c - 1])
            rows.append(wt)
        w_out = np.vstack(rows).reshape(-1, order='F')
    else:
        w_out = rows[0]
    return MAPDcResult(ql, w_out)


# ========== Discrete-time MAP/MAP/1 and PH/PH/1 ==========

@dataclass
class DTQueueResult:
    """Queue length, waiting and sojourn time distributions of a discrete-time single-class queue."""
    queue_length: np.ndarray  # ql(i) = Prob[(i-1) customers in the system]
    wait: np.ndarray  # wait(i) = Prob[waiting time = (i-1) slots]
    soj: np.ndarray  # soj(i) = Prob[sojourn time = (i-1) slots]


def _dt_wait_soj(stva, ms, Sd, Sexit, t0, avgs):
    """Waiting and sojourn time pmfs from the arrival-epoch vector, as Q_DT_MAP_MAP_1.m and Q_DT_PH_PH_1.m compute them.

    stva is (levels x ms) after normalization; Sd is the no-completion block, Sexit the completion block (ms x ms) with
    Sexit applied as in the reference ([0 temp] shift); Sd = D0, Sexit = D1 for a MAP, Sd = S, Sexit = s*beta for PH.
    t0 is the completion vector the recursion starts from: D1*1 for a MAP, s for PH.
    """
    ln = stva.shape[0]
    flat = stva.reshape(-1)
    cap = ln * 2 * int(np.ceil(1 / avgs))
    wait = np.zeros(max(cap, 1))
    soj = np.zeros(max(cap, 1))
    T = np.zeros((ms, ln))
    T[:, 0] = t0
    wait[0] = np.sum(flat[:ms])
    soj[0] = 0.0
    i, j = 2, 2
    while min(np.sum(wait), np.sum(soj)) < 1 - 1e-10:
        if j > wait.size:
            wait = np.concatenate([wait, np.zeros(wait.size)])
            soj = np.concatenate([soj, np.zeros(soj.size)])
        tv = T[:, :i - 1].reshape(-1, order='F')
        wait[j - 1] = flat[ms:i * ms] @ tv
        soj[j - 1] = flat[:(i - 1) * ms] @ tv
        prev = T[:, :i - 1]
        T[:, :i] = (Sd @ np.hstack([prev, np.zeros((ms, 1))]) + Sexit @ np.hstack([np.zeros((ms, 1)), prev]))
        i = min(i + 1, ln)
        j += 1
    return _last_above(wait, 1e-10), _last_above(soj, 1e-10)


def q_dt_map_map_1(C0: np.ndarray, C1: np.ndarray, D0: np.ndarray, D1: np.ndarray, mode: str = 'CR',
                   max_num_comp: int = 1000, verbose: int = 0, opt_qbd_cr: Optional[dict] = None,
                   opt_qbd_fi: Optional[dict] = None, opt_qbd_is: Optional[dict] = None,
                   opt_qbd_lr: Optional[dict] = None, opt_qbd_ni: Optional[dict] = None) -> DTQueueResult:
    """
    Discrete-time MAP/MAP/1/FCFS queue. Port of Q_DT_MAP_MAP_1.m.

    Args:
        C0, C1: Discrete-time MAP arrival process (ma x ma)
        D0, D1: Discrete-time MAP service process (ms x ms)
        mode: QBD solver for R, 'CR', 'FI', 'IS', 'LR' or 'NI'
        max_num_comp: Maximum number of components of the measures
        verbose: Print progress every verbose steps (0: never)
        opt_qbd_*: Keyword options of the QBD solver the mode selects

    Returns:
        DTQueueResult with the queue length, waiting time and sojourn time distributions
    """
    _parse_dt_map(C0, 'C0', C1, 'C1')
    _parse_dt_map(D0, 'D0', D1, 'D1')
    mode = _opt_mode('Q_DT_MAP_MAP_1', mode, ('CR', 'FI', 'IS', 'LR', 'NI'), 'CR')
    opts = {'CR': opt_qbd_cr, 'FI': opt_qbd_fi, 'IS': opt_qbd_is, 'LR': opt_qbd_lr, 'NI': opt_qbd_ni}
    _check_unused(mode, [(k, v) for k, v in opts.items()], 'QBD')
    C0, C1, D0, D1 = (np.asarray(X, dtype=float) for X in (C0, C1, D0, D1))

    ma = C0.shape[0]
    avga = float(stat(C0 + C1) @ C1 @ np.ones(ma))
    ms = D0.shape[0]
    avgs = float(stat(D0 + D1) @ D1 @ np.ones(ms))
    mtot = ms * ma
    rho = avga / avgs
    if rho >= 1:
        raise ValueError(f"The load {rho} of the system exceeds one")

    Am1 = np.kron(C0, D1)
    A0 = np.kron(C0, D0) + np.kron(C1, D1)
    A1 = np.kron(C1, D0)
    Bm1 = np.kron(C0, D1)
    B0 = np.kron(C0, np.eye(ms))
    B1 = np.kron(C1, np.eye(ms))
    R = _qbd_solve_r(Am1, A0, A1, mode, opts=opts)
    stv = qbd_pi(Bm1, B0, R, max_num_comp=max_num_comp, verbose=verbose,
                 boundary=np.vstack([B1, A0 + R @ Am1]))
    ql = np.array([np.sum(stv[i * mtot:(i + 1) * mtot]) for i in range(stv.size // mtot)])

    lv = stv.reshape(-1, mtot)
    c1 = np.sum(C1, axis=1).reshape(-1, 1)
    stva = (lv[1:] @ np.kron(c1, D1)
            + np.vstack([lv[:1] @ np.kron(c1, np.eye(ms)), lv[1:-1] @ np.kron(c1, D0)]))
    stva = stva / np.sum(stva)
    wait, soj = _dt_wait_soj(stva, ms, D0, D1, np.sum(D1, axis=1), avgs)
    return DTQueueResult(ql, wait, soj)


def q_dt_ph_ph_1(alpha: np.ndarray, T: np.ndarray, beta: np.ndarray, S: np.ndarray, max_num_comp: int = 1000,
                 verbose: int = 0) -> DTQueueResult:
    """
    Discrete-time PH/PH/1/FCFS queue. Port of Q_DT_PH_PH_1.m (Alfa's reduction to a smaller QBD).

    Args:
        alpha, T: Discrete-time PH interarrival time (1 x ma, ma x ma)
        beta, S: Discrete-time PH service time (1 x ms, ms x ms)
        max_num_comp: Maximum number of components of the measures
        verbose: Print progress every verbose steps (0: never)

    Returns:
        DTQueueResult with the queue length, waiting time and sojourn time distributions
    """
    alpha = _as_row(alpha)
    beta = _as_row(beta)
    T = np.atleast_2d(np.asarray(T, dtype=float))
    S = np.atleast_2d(np.asarray(S, dtype=float))
    _parse_dt_ph(alpha, 'alpha', T, 'T')
    _parse_dt_ph(beta, 'beta', S, 'S')

    ma = alpha.shape[1]
    t = (np.ones(ma) - T @ np.ones(ma)).reshape(-1, 1)
    avga = float((alpha @ la.inv(np.eye(ma) - T) @ np.ones(ma)).item())
    ms = beta.shape[1]
    sv = (np.ones(ms) - S @ np.ones(ms)).reshape(-1, 1)
    avgs = float((beta @ la.inv(np.eye(ms) - S) @ np.ones(ms)).item())
    mtot = ma * ms
    rho = avgs / avga
    if rho >= 1:
        raise ValueError(f"The load {rho} of the system exceeds one")

    A0 = np.kron(t @ alpha, S)
    A1 = np.kron(T, S) + np.kron(t @ alpha, sv @ beta)
    B0 = np.kron(t @ alpha, np.eye(ms))
    inv_ts = la.inv(np.eye(mtot) - np.kron(T, S))
    a_i = np.kron(alpha, np.eye(ms))
    i_b = np.kron(np.eye(ma), beta)
    A0pp = a_i @ inv_ts @ np.kron(t, S)
    A0mp = i_b @ inv_ts @ np.kron(t, S)
    A2pm = a_i @ inv_ts @ np.kron(T, sv)
    A2mm = i_b @ inv_ts @ np.kron(T, sv)
    A1pp = a_i @ inv_ts @ np.kron(t, sv @ beta)
    A1mp = i_b @ inv_ts @ np.kron(t, sv @ beta)

    A0n = np.block([[A0pp, np.zeros((ms, ma))], [A0mp, np.zeros((ma, ma))]])
    A2n = np.block([[np.zeros((ms, ms)), A2pm], [np.zeros((ma, ms)), A2mm]])
    A1n = np.block([[A1pp, np.zeros((ms, ma))], [A1mp, np.zeros((ma, ma))]])

    # Gamma by cyclic reduction on the reduced QBD.
    n = ma + ms
    itB0 = la.inv(np.eye(n) - A1n) @ A0n
    itB2 = la.inv(np.eye(n) - A1n) @ A2n
    Gamma = itB2[:ms, ms:].copy()
    itT = itB0
    while la.norm(np.ones(ms) - Gamma @ np.ones(ma)) > 1e-10:
        itA1 = itB0 @ itB2 + itB2 @ itB0
        inv_a1 = la.inv(np.eye(n) - itA1)
        itB0, itB2 = inv_a1 @ (itB0 @ itB0), inv_a1 @ (itB2 @ itB2)
        tmp = itT @ itB2
        Gamma = Gamma + tmp[:ms, ms:]
        itT = itT @ itB0
    inv_g = la.inv(np.eye(ma) - A0mp @ Gamma)
    Gm = inv_g @ A2mm + inv_g @ A1mp @ Gamma

    Gstar = la.inv(np.eye(mtot) - A1) @ (np.kron(T, sv @ beta) + np.kron(t, S) @ Gamma @ Gm @ i_b)
    Rstar = A0 @ la.inv(np.eye(mtot) - A1 - A0 @ Gstar)
    Rstar0 = B0 @ la.inv(np.eye(mtot) - A1 - A0 @ Gstar)

    inv_t = la.inv(np.eye(ma) - T)
    bg = beta @ Gamma @ inv_t
    first = np.kron((1 - rho) / float((bg @ np.ones(ma)).item()) * bg, beta).reshape(-1)
    stv = [first, first @ Rstar0]
    sumpi = float(np.sum(stv[0]) + np.sum(stv[1]))
    numit = 2
    while sumpi < 1 - 1e-10 and numit < 1 + max_num_comp:
        stv.append(stv[-1] @ Rstar)
        numit += 1
        sumpi += float(np.sum(stv[-1]))
        if verbose > 0 and numit % verbose == 0:
            print(f"Accumulated mass after {numit} iterations: {sumpi}")
    lv = np.vstack(stv)
    ql = np.sum(lv, axis=1)
    if numit == 1 + max_num_comp:
        warnings.warn(f"Maximum Number of Components {numit - 1} reached")

    stva = (lv[1:] @ np.kron(t, sv @ beta)
            + np.vstack([lv[:1] @ np.kron(t, np.eye(ms)), lv[1:-1] @ np.kron(t, S)]))
    stva = stva / np.sum(stva)
    wait, soj = _dt_wait_soj(stva, ms, S, sv @ beta, sv.reshape(-1), avgs)
    return DTQueueResult(ql, wait, soj)


# ========== Discrete-time multiclass queues ==========

@dataclass
class DTMulticlassResult:
    """Per-type and overall distributions of a discrete-time multiclass queue (lists are indexed by type)."""
    queue_length: Optional[List[np.ndarray]]  # ql[k][i] = Prob[i type-k customers in the system]; None if not computed
    queue_length_total: Optional[np.ndarray]  # qlT[i] = Prob[i customers in the system]
    wait: List[np.ndarray]  # wait[k][i] = Prob[a type-k customer waits i slots]
    wait_total: np.ndarray
    soj: List[np.ndarray]  # soj[k][i] = Prob[a type-k customer stays i slots]
    soj_total: np.ndarray


def _ph_blocks(alpha, S):
    """smk offsets, Tser = blkdiag(S_k), tser = exit vector, as the MMAP[K]/SM[K] PH[K] drivers assemble them."""
    K = len(alpha)
    smk = [0]
    for a in alpha:
        smk.append(smk[-1] + a.shape[1])
    mser = smk[-1]
    Tser = np.zeros((mser, mser))
    tser = np.zeros(mser)
    for k in range(K):
        Tser[smk[k]:smk[k + 1], smk[k]:smk[k + 1]] = S[k]
        tser[smk[k]:smk[k + 1]] = 1 - np.sum(S[k], axis=1)
    return smk, mser, Tser, tser


def _as_row(a):
    a = np.asarray(a, dtype=float)
    return a.reshape(1, -1) if a.ndim < 2 else a


def q_dt_mmapk_phk_1(D0: np.ndarray, D: List[np.ndarray], alpha: List[np.ndarray], S: List[np.ndarray],
                     mode: str = 'CR', max_num_comp: int = 1000, verbose: int = 0,
                     opt_qbd_cr: Optional[dict] = None, opt_qbd_fi: Optional[dict] = None,
                     opt_qbd_is: Optional[dict] = None, opt_qbd_lr: Optional[dict] = None,
                     opt_qbd_ni: Optional[dict] = None) -> DTMulticlassResult:
    """
    Discrete-time MMAP[K]/PH[K]/1/FCFS queue. Port of Q_DT_MMAPK_PHK_1.m.

    Args:
        D0: Discrete-time MMAP[K] no-arrival matrix (m x m)
        D: List of K matrices; D[k] holds the type-k arrival probabilities
        alpha, S: Lists of K discrete-time PH service times (1 x mk, mk x mk)
        mode: QBD solver for R, 'CR', 'FI', 'IS', 'LR' or 'NI'
        max_num_comp, verbose, opt_qbd_*: as in q_dt_map_map_1

    Returns:
        DTMulticlassResult with per-type and overall queue length, waiting and sojourn time distributions
    """
    alpha = [_as_row(a) for a in alpha]
    S = [np.atleast_2d(np.asarray(Sk, dtype=float)) for Sk in S]
    K = len(alpha)
    _parse_dt_mmapk(D0, 'D0', D, 'D')
    for i in range(K):
        _parse_dt_ph(alpha[i], f"alpha_{i + 1}", S[i], f"S_{i + 1}")
    mode = _opt_mode('Q_DT_MMAPK_PHK_1', mode, ('CR', 'FI', 'IS', 'LR', 'NI'), 'CR')
    opts = {'CR': opt_qbd_cr, 'FI': opt_qbd_fi, 'IS': opt_qbd_is, 'LR': opt_qbd_lr, 'NI': opt_qbd_ni}
    _check_unused(mode, list(opts.items()), 'QBD')
    D0 = np.asarray(D0, dtype=float)
    D = [np.asarray(Dk, dtype=float) for Dk in D]

    m = D0.shape[0]
    smk, mser, Tser, tser = _ph_blocks(alpha, S)
    mtot = mser * m
    Dsum = D0 + sum(D)
    piD = stat(Dsum)
    lambdas = np.array([float(piD @ D[i] @ np.ones(m)) for i in range(K)])
    means = np.array([float(np.sum(alpha[i] @ la.inv(np.eye(alpha[i].shape[1]) - S[i]))) for i in range(K)])
    load = float(lambdas @ means)
    if load >= 1:
        raise ValueError(f"The load {load} of the system exceeds one")

    L = np.zeros((m, mtot))
    for i in range(K):
        L[:, m * smk[i]:m * smk[i + 1]] = np.kron(alpha[i], D[i])
    tcol = tser.reshape(-1, 1)
    A0 = np.block([[np.zeros((m, m + mtot))], [np.zeros((mtot, m)), np.kron(Tser, np.eye(m))]])
    A1 = np.block([[np.zeros((m, m)), L], [np.zeros((mtot, m)), np.kron(tcol, L)]])
    A2 = np.block([[D0, np.zeros((m, mtot))], [np.kron(tcol, D0), np.zeros((mtot, mtot))]])
    B0 = np.hstack([np.zeros((m, m)), L])
    B1 = D0
    B2 = np.vstack([D0, np.kron(tcol, D0)])

    R = _qbd_solve_r(A2, A1, A0, mode, opts=opts)
    pi = qbd_pi(B2, B1, R, max_num_comp=max_num_comp, verbose=verbose, boundary=np.vstack([B0, A1 + R @ A2]))

    pi0 = pi[:m]
    lv = pi[m:].reshape(-1, mtot + m).T  # (m + mtot) x levels, column l = level l+1
    cc = np.sum(lv[:m, :])
    pi0 = pi0 / (1 - cc)
    lv = lv[m:, :] / (1 - cc)
    nl = lv.shape[1]

    piS = lv.reshape(mser, m, nl).sum(axis=1)
    soj = []
    for k in range(K):
        sk = np.zeros(nl + 1)
        sk[1:] = tser[smk[k]:smk[k + 1]] @ piS[smk[k]:smk[k + 1], :]
        soj.append(sk / lambdas[k])
    sojT = sum(lambdas[i] * soj[i] for i in range(K)) / np.sum(lambdas)

    piW = (lv.T @ np.kron(tcol, np.eye(m)))
    maxwait = piW.shape[0] - 1
    piW = piW.reshape(-1)
    Dmatse = np.zeros(((maxwait + 1) * m, K))
    for k in range(K):
        temp = np.sum(D[k], axis=1)
        for i in range(maxwait + 1):
            Dmatse[i * m:(i + 1) * m, k] = temp
            temp = D0 @ temp
    wait = []
    for k in range(K):
        wk = np.zeros(maxwait + 1)
        for n in range(1, maxwait + 1):
            wk[n] = piW[n * m:(maxwait + 1) * m] @ Dmatse[:m * (maxwait + 1 - n), k]
        wk = wk / lambdas[k]
        wk[0] = 1 - np.sum(wk)
        wait.append(wk)
    waitT = sum(lambdas[i] * wait[i] for i in range(K)) / np.sum(lambdas)

    piTA = np.zeros((m * K, nl))
    for k in range(K):
        for j in range(m):
            piTA[m * k + j, :] = np.sum(lv[m * smk[k] + j:m * smk[k + 1]:m, :], axis=0)
    piA = np.zeros((m, nl))
    for j in range(m):
        piA[j, :] = np.sum(piTA[j::m, :], axis=0)

    ql = []
    Dtemps = np.zeros((m, nl + 1))
    for k in range(K):
        piAk = piA - piTA[m * k:m * (k + 1), :]
        qk = np.zeros(nl + 1)
        qk[0] = np.sum(pi0)
        Dnok = Dsum - D[k]
        Dtemps[:, 0] = 1.0
        for i in range(1, nl + 1):
            qk[:i] += piAk[:, i - 1] @ Dtemps[:, :i]
            qk[1:i + 1] += piTA[m * k:m * (k + 1), i - 1] @ Dtemps[:, :i]
            prev = Dtemps[:, :i].copy()
            Dtemps[:, :i + 1] = (np.hstack([Dnok @ prev, np.zeros((m, 1))])
                                 + np.hstack([np.zeros((m, 1)), D[k] @ prev]))
        ql.append(_last_above(qk, 1e-10))

    Dtemps = np.zeros((m, nl + 1))
    Dtemps[:, 0] = 1.0
    qlT = np.zeros(nl + 1)
    qlT[0] = np.sum(pi0)
    D1 = Dsum - D0
    for i in range(1, nl + 1):
        qlT[1:i + 1] += piA[:, i - 1] @ Dtemps[:, :i]
        prev = Dtemps[:, :i].copy()
        Dtemps[:, :i + 1] = np.hstack([D0 @ prev, np.zeros((m, 1))]) + np.hstack([np.zeros((m, 1)), D1 @ prev])
    qlT = _last_above(qlT, 1e-10)
    return DTMulticlassResult(ql, qlT, wait, waitT, soj, sojT)


def q_dt_mmapk_smk_1(D0: np.ndarray, D: List[np.ndarray], C: List[np.ndarray], mode: str = 'CR',
                     max_num_comp: int = 1000, verbose: int = 0, opt_mg1_cr: Optional[dict] = None,
                     opt_mg1_fi: Optional[dict] = None, opt_mg1_is: Optional[dict] = None,
                     opt_mg1_rr: Optional[dict] = None) -> DTMulticlassResult:
    """
    Discrete-time MMAP[K]/SM[K]/1/FCFS queue. Port of Q_DT_MMAPK_SMK_1.m.

    Args:
        D0, D: Discrete-time MMAP[K] arrival process (m x m each)
        C: List of K service SM matrices, C[k] = [C_k(1) ... C_k(tmax_k)] (ms x ms*tmax_k): C_k(t)[j, j'] is the
            probability of a type-k service of t slots moving the service phase from j to j'
        mode: M/G/1 solver for G, 'CR', 'FI', 'IS' or 'RR'
        max_num_comp, verbose: as in q_dt_map_map_1
        opt_mg1_*: Keyword options of the M/G/1 solver the mode selects

    Returns:
        DTMulticlassResult with per-type and overall waiting and sojourn time distributions (no queue lengths)
    """
    K = len(D)
    _parse_dt_mmapk(D0, 'D0', D, 'D')
    _parse_dt_smk(C, 'C', 0)
    mode = _opt_mode('Q_DT_MMAPK_SMK_1', mode, ('CR', 'FI', 'IS', 'RR'), 'CR')
    opts = {'CR': opt_mg1_cr, 'FI': opt_mg1_fi, 'IS': opt_mg1_is, 'RR': opt_mg1_rr}
    _check_unused(mode, list(opts.items()), 'MG1')
    D0 = np.asarray(D0, dtype=float)
    D = [np.asarray(Dk, dtype=float) for Dk in D]
    C = [np.asarray(Ck, dtype=float) for Ck in C]

    ma = D0.shape[0]
    ms = C[0].shape[0]
    tmax = [Ck.shape[1] // ms for Ck in C]
    T = max(tmax)
    mtot = ma * ms
    Dplus = sum(D)
    thetaA = stat(D0 + Dplus)
    blocks = [[C[k][:, t * ms:(t + 1) * ms] for t in range(tmax[k])] for k in range(K)]
    thetaS = stat(sum(blocks[0]))
    lambdas = np.array([float(thetaA @ D[k] @ np.ones(ma)) for k in range(K)])
    means = np.array([float(thetaS @ sum((t + 1) * blocks[k][t] for t in range(tmax[k])) @ np.ones(ms))
                      for k in range(K)])
    load = float(lambdas @ means)
    if load >= 1:
        raise ValueError(f"The load {load} of the system exceeds one")

    A = np.zeros((mtot, (T + 1) * mtot))
    A[:, :mtot] = np.kron(D0, np.eye(ms))
    for k in range(K):
        for t in range(tmax[k]):
            A[:, (t + 1) * mtot:(t + 2) * mtot] += np.kron(D[k], blocks[k][t])

    solver = {'CR': mg1_cr, 'FI': mg1_fi, 'IS': mg1_is, 'RR': mg1_rr}[mode]
    G = solver(A, **(opts[mode] or {}))
    pi = mg1_pi(None, A, G, max_num_comp=max_num_comp, verbose=verbose)
    nlev = pi.size // mtot

    def lvl(i):
        return pi[i * mtot:(i + 1) * mtot]

    lambdaA = float(np.sum(lambdas))
    size_w = nlev - 1

    def wait_of(vec, rate):
        w = np.zeros(size_w)
        if size_w >= 1:
            w[0] = (lvl(0) + lvl(1)) @ vec / rate
        for i in range(2, size_w + 1):
            w[i - 1] = lvl(i) @ vec / rate
        return _last_above(w, 1e-10)

    waitT = wait_of(np.kron(np.sum(Dplus, axis=1), np.ones(ms)), lambdaA)
    wait = [wait_of(np.kron(np.sum(D[k], axis=1), np.ones(ms)), lambdas[k]) for k in range(K)]

    # Ctilde_k(:, t) = (D_k 1) kron (C_k(t) 1): the probability that a type-k arrival brings a t-slot service.
    Ctk = []
    Ctilde = np.zeros((mtot, T))
    for k in range(K):
        ck = np.column_stack([np.sum(blocks[k][t], axis=1) for t in range(tmax[k])])
        ck = np.kron(np.sum(D[k], axis=1).reshape(-1, 1), ck)
        Ctk.append(ck)
        Ctilde[:, :tmax[k]] += ck

    size_s = nlev + T

    def soj_of(Ct, tm, rate):
        out = np.zeros(size_s)
        for n in range(1, size_s + 1):
            v = float(lvl(0) @ Ct[:, n - 1]) if n <= tm else 0.0
            for lev in range(max(1, n + 1 - tm), min(n, nlev - 1) + 1):
                v += float(lvl(lev) @ Ct[:, n - lev])
            out[n - 1] = v / rate
        return _last_above(np.concatenate([[0.0], out]), 1e-10)

    sojT = soj_of(Ctilde, T, lambdaA)
    soj = [soj_of(Ctk[k], tmax[k], lambdas[k]) for k in range(K)]
    return DTMulticlassResult(None, None, wait, waitT, soj, sojT)




def _grow(M, nrows, ncols):
    """MATLAB's grow-on-assignment: M padded with zeros to at least nrows x ncols."""
    r, c = M.shape
    if nrows <= r and ncols <= c:
        return M
    out = np.zeros((max(r, nrows), max(c, ncols)))
    out[:r, :c] = M
    return out


def _dt_shift_block(Dtemps, row0, prev_up, prev_stay, m):
    """Write [0 prev_up] + [prev_stay 0] into rows row0:row0+m, then set column 0 to one minus the rest of the row."""
    i = prev_stay.shape[1] if prev_stay is not None else prev_up.shape[1]
    Dtemps = _grow(Dtemps, row0 + m, i + 1)
    blk = np.zeros((m, i + 1))
    blk[:, 1:] += prev_up
    if prev_stay is not None:
        blk[:, :i] += prev_stay
    Dtemps[row0:row0 + m, :i + 1] = blk
    Dtemps[row0:row0 + m, 0] = 1 - np.sum(Dtemps[row0:row0 + m, 1:i + 1], axis=1)
    return Dtemps


def q_dt_smk_phk_1(D: List[np.ndarray], alpha: List[np.ndarray], S: List[np.ndarray], mode: str = 'CR',
                   max_num_comp: int = 1000, verbose: int = 0, opt_gim1_r: Optional[list] = None
                   ) -> DTMulticlassResult:
    """
    Discrete-time SM[K]/PH[K]/1/FCFS queue. Port of Q_DT_SMK_PHK_1.m.

    Args:
        D: List of K arrival SM matrices, D[k] = [Dk(1) ... Dk(Imax)] (m x m*Imax): Dk(i)[j, j'] is the probability
            of a type-k arrival after i slots with the phase moving from j to j'
        alpha, S: Lists of K discrete-time PH service times (1 x mk, mk x mk)
        mode: 'CR', 'FI', 'IS' or 'RR', handed to GIM1_R as the reference does (see below)
        max_num_comp, verbose: as in q_dt_map_map_1
        opt_gim1_r: Positional and keyword arguments after the mode, as the reference's OptGIM1_R cell

    Returns:
        DTMulticlassResult with per-type and overall queue length, waiting and sojourn time distributions
    """
    mode = _opt_mode('Q_DT_SMK_PHK_1', mode, ('CR', 'FI', 'IS', 'RR'), 'CR')
    alpha = [_as_row(a) for a in alpha]
    S = [np.atleast_2d(np.asarray(Sk, dtype=float)) for Sk in S]
    _parse_dt_smk(D, 'D', 1)
    K = len(alpha)
    for i in range(K):
        _parse_dt_ph(alpha[i], f"alpha_{i + 1}", S[i], f"S_{i + 1}")
    D = [np.asarray(Dk, dtype=float) for Dk in D]

    m = D[0].shape[0]
    smk, mser, Tser, tser = _ph_blocks(alpha, S)
    mtot = mser * m
    maxIs = [Dk.shape[1] // m for Dk in D]
    maxI = max(maxIs)
    blocks = [[D[k][:, i * m:(i + 1) * m] for i in range(maxIs[k])] for k in range(K)]
    Dsums = [sum(b) for b in blocks]
    meanI = sum((i + 1) * blocks[k][i] for k in range(K) for i in range(maxIs[k]))
    Dsum = sum(Dsums)
    piD = stat(Dsum)
    lam = 1 / float(piD @ meanI @ np.ones(m))
    lambdas = np.array([lam * float(piD @ Dsums[k] @ np.ones(m)) for k in range(K)])
    means = np.array([float(np.sum(alpha[k] @ la.inv(np.eye(alpha[k].shape[1]) - S[k]))) for k in range(K)])
    load = float(lambdas @ means)
    if load >= 1:
        raise ValueError(f"The load {load} of the system exceeds one")

    Dmats = np.zeros((m * maxI, m * K))
    Dmatssum = np.zeros((m * maxI, m))
    for k in range(K):
        for i in range(maxIs[k]):
            Dmats[i * m:(i + 1) * m, k * m:(k + 1) * m] = blocks[k][i]
            Dmatssum[i * m:(i + 1) * m, :] += blocks[k][i]

    A0 = np.kron(Tser, np.eye(m))
    Temp = np.zeros((m * maxI, mtot))
    for k in range(K):
        Temp[:, m * smk[k]:m * smk[k + 1]] = np.kron(alpha[k], Dmats[:, k * m:(k + 1) * m])
    tcol = tser.reshape(-1, 1)
    A = np.zeros((mtot, mtot * (maxI + 1)))
    A[:, :mtot] = A0
    for i in range(1, maxI + 1):
        A[:, i * mtot:(i + 1) * mtot] = np.kron(tcol, Temp[(i - 1) * m:i * m, :])

    _gim1_args = _smk_gim1_args(mode, opt_gim1_r)
    R = gim1_r_dual(A, *_gim1_args[0], **_gim1_args[1])

    theta_tot = stat(sum(A[:, i * mtot:(i + 1) * mtot] for i in range(maxI + 1)))
    # The reference preallocates the levels a geometric tail needs to fall below 1e-12 and keeps that many rows.
    prealloc = int(np.ceil(np.log(1e-12) / np.log(np.max(np.abs(np.linalg.eigvals(R))))))
    rows = [load * theta_tot @ (np.eye(mtot) - R)]
    sumpi = float(np.sum(rows[0]))
    i = 2
    while sumpi < load * (1 - 1e-12) and i < 1 + max_num_comp:
        rows.append(rows[-1] @ R)
        sumpi += float(np.sum(rows[-1]))
        i += 1
        if verbose > 0 and i % verbose == 0:
            print(f"Accumulated mass after {i} iterations: {sumpi}")
    if i == 1 + max_num_comp:
        warnings.warn(f"Maximum Number of Components {i - 1} reached")
    P = np.zeros((max(prealloc, len(rows)), mtot))
    P[:len(rows)] = np.vstack(rows)
    nl = P.shape[0]

    piS = P.reshape(nl, mser, m).sum(axis=2).T
    soj = []
    for k in range(K):
        sk = np.zeros(nl + 1)
        sk[1:] = tser[smk[k]:smk[k + 1]] @ piS[smk[k]:smk[k + 1], :]
        soj.append(sk / lambdas[k])
    sojT = sum(lambdas[k] * soj[k] for k in range(K)) / lam

    maxwait = nl - 1
    piT = (P @ np.kron(tcol, np.eye(m))).reshape(-1)
    Dmatse = np.column_stack([np.sum(Dmats[:, k * m:(k + 1) * m], axis=1) for k in range(K)])
    wait = []
    for k in range(K):
        wk = np.zeros(maxwait + 1)
        for n in range(1, maxwait + 1):
            wk[n] = (piT[n * m:min(maxwait + 1, n + maxIs[k]) * m]
                     @ Dmatse[:m * min(maxIs[k], maxwait + 1 - n), k])
        wk = wk / lambdas[k]
        wk[0] = 1 - np.sum(wk)
        wait.append(wk)
    waitT = sum(lambdas[k] * wait[k] for k in range(K)) / np.sum(lambdas)

    piTA = np.zeros((nl, m * K))
    for k in range(K):
        for j in range(m):
            piTA[:, m * k + j] = np.sum(P[:, m * smk[k] + j:m * smk[k + 1]:m], axis=1)
    piA = np.zeros((nl, m))
    for j in range(m):
        piA[:, j] = np.sum(piTA[:, j::m], axis=1)

    ql = []
    for k in range(K):
        Dtemps = np.zeros((m * maxI, nl))
        piAk = piA - piTA[:, m * k:m * (k + 1)]
        qk = np.zeros(nl + 1)
        qk[0] = 1 - load
        mk = maxIs[k]
        # Dkmats = [Dk(maxIs) ... Dk(1)], Dnokmats = [Dnok(maxI) ... Dnok(1)]
        Dkmats = np.hstack([Dmats[(i - 1) * m:i * m, k * m:(k + 1) * m] for i in range(mk, 0, -1)])
        Dnokmats = np.hstack([Dmatssum[(i - 1) * m:i * m, :] - Dmats[(i - 1) * m:i * m, k * m:(k + 1) * m]
                              for i in range(maxI, 0, -1)])
        Dtemps[:m, 0] = 1.0
        for i in range(1, maxI):
            cur = Dtemps[(i - 1) * m:i * m, :i]
            qk[:i] += piAk[i - 1] @ cur
            qk[1:i + 1] += piTA[i - 1, m * k:m * (k + 1)] @ cur
            if i < mk:
                up = Dkmats[:, m * (mk - i):] @ Dtemps[:m * i, :i]
            else:
                up = Dkmats @ Dtemps[(i - mk) * m:m * i, :i]
            stay = Dnokmats[:, m * (maxI - i):] @ Dtemps[:m * i, :i]
            Dtemps = _dt_shift_block(Dtemps, i * m, up, stay, m)
        for i in range(maxI, nl + 1):
            cur = Dtemps[(maxI - 1) * m:maxI * m, :i]
            qk[:i] += piAk[i - 1] @ cur
            qk[1:i + 1] += piTA[i - 1, m * k:m * (k + 1)] @ cur
            up = Dkmats @ Dtemps[(maxI - mk) * m:m * maxI, :i]
            stay = Dnokmats @ Dtemps[:, :i]
            Dtemps = _dt_shift_block(Dtemps, maxI * m, up, stay, m)
            Dtemps = Dtemps[m:, :]
        ql.append(_last_above(qk, 1e-14))

    Dtemps = np.zeros((m * maxI, nl))
    qlT = np.zeros(nl + 1)
    qlT[0] = 1 - load
    DTmats = np.hstack([Dmatssum[(i - 1) * m:i * m, :] for i in range(maxI, 0, -1)])
    Dtemps[:m, 0] = 1.0
    for i in range(1, maxI):
        qlT[1:i + 1] += piA[i - 1] @ Dtemps[(i - 1) * m:i * m, :i]
        up = DTmats[:, m * (maxI - i):] @ Dtemps[:m * i, :i]
        Dtemps = _dt_shift_block(Dtemps, i * m, up, None, m)
    for i in range(maxI, nl + 1):
        qlT[1:i + 1] += piA[i - 1] @ Dtemps[(maxI - 1) * m:maxI * m, :i]
        up = DTmats @ Dtemps[:, :i]
        Dtemps = _dt_shift_block(Dtemps, maxI * m, up, None, m)
        Dtemps = Dtemps[m:, :]
    qlT = _last_above(qlT, 1e-14)
    return DTMulticlassResult(ql, qlT, wait, waitT, soj, sojT)


def _smk_gim1_args(mode, opt_gim1_r):
    """The GIM1_R call Q_DT_SMK_PHK_1.m makes: GIM1_R(A, Mode, OptGIM1_R{:}).

    The reference passes the Mode where GIM1_R expects its Dual, and Mode is never 'R' or 'A', so GIM1_R always takes
    its Bright-dual branch ('B'); its Algor is then the first entry of OptGIM1_R, and without one the reference stops
    for want of an argument. opt_gim1_r = [algor] or [algor, {keyword options of the G solver}].
    """
    if not opt_gim1_r:
        raise ValueError("Q_DT_SMK_PHK_1: GIM1_R receives the Mode as its Dual and needs its Algor from OptGIM1_R, "
                         "e.g. opt_gim1_r=['CR']")
    algor = opt_gim1_r[0]
    kw = dict(opt_gim1_r[1]) if len(opt_gim1_r) > 1 else {}
    return ('B', algor), kw


__all__ = [
    'MAPMAP1Result',
    'MAPMAP1Options',
    'q_ct_map_map_1',
    'q_ct_map_m_c',
    'q_ct_ph_ph_1',
    'q_ct_mmapk_phk_1',
    'q_rap_rap_1',
    'q_sylvest',
    'MAPMcResult',
    'PHPH1Result',
    'MMAPKPHK1Result',
    'mm1_queue',
    'mmk_queue',
    'MAPDcResult',
    'DTQueueResult',
    'DTMulticlassResult',
    'q_ct_map_d_c',
    'q_dt_map_map_1',
    'q_dt_ph_ph_1',
    'q_dt_mmapk_phk_1',
    'q_dt_mmapk_smk_1',
    'q_dt_smk_phk_1',
]

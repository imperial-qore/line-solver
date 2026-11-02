"""
MAP/D/c queue analysis using Non-Skip-Free (NSF) Markov chain methods.

Implements the Q-MAM algorithm for MAP/D/c queues with:
- Markovian Arrival Process (MAP) arrivals
- Deterministic service times
- c parallel FCFS servers

References:
    Van Houdt, B. "Q-MAM: A Toolbox for Numerical Analysis of MMAP[K]/G[K]/1
    Queues." ACM Transactions on Mathematical Software, 2011.
"""

import numpy as np
from scipy import linalg
from typing import Dict, Tuple, Optional
from dataclasses import dataclass

# Import CTMC solver from mc module
from ..mc import ctmc_solve


@dataclass
class MapDcResult:
    """Result container for MAP/D/c queue analysis."""
    mean_queue_length: float
    mean_waiting_time: float
    mean_sojourn_time: float
    utilization: float
    queue_length_dist: np.ndarray
    waiting_time_dist: np.ndarray
    analyzer: str


def qsys_mapdc(
    D0: np.ndarray,
    D1: np.ndarray,
    s: float,
    c: int,
    max_num_comp: int = 1000,
    num_steps: int = 1,
    verbose: int = 0
) -> Dict:
    """
    Analyze MAP/D/c queue (MAP arrivals, deterministic service, c servers).

    Uses Non-Skip-Free (NSF) Markov chain analysis embedding at deterministic
    service intervals. Multiple arrivals can occur per interval.

    Args:
        D0: MAP hidden transition matrix (n x n).
        D1: MAP arrival transition matrix (n x n).
        s: Deterministic service time (positive scalar).
        c: Number of servers.
        max_num_comp: Maximum number of queue length components (default 1000).
        num_steps: Number of waiting time distribution points per interval (default 1).
        verbose: Verbosity level (default 0).

    Returns:
        dict: Performance metrics including:
            - mean_queue_length: Mean number of customers in system
            - mean_waiting_time: Mean waiting time in queue
            - mean_sojourn_time: Mean sojourn time (waiting + service)
            - utilization: Server utilization (per server)
            - queue_length_dist: Queue length distribution P(Q=n)
            - waiting_time_dist: Waiting time CDF at discrete points
            - analyzer: Analyzer identifier
    """
    D0 = np.asarray(D0, dtype=np.float64)
    D1 = np.asarray(D1, dtype=np.float64)
    m = D0.shape[0]

    # Validate inputs
    assert D0.shape == (m, m) and D1.shape == (m, m), "D0 and D1 must be square matrices"
    assert s > 1e-14, "Service time s must be strictly positive"
    assert c >= 1, "Number of servers c must be at least 1"

    # Uniformization constant
    lam = np.max(np.abs(np.diag(D0)))
    P0 = D0 / lam + np.eye(m)
    P1 = D1 / lam

    # Test load
    Q = D0 + D1
    theta = ctmc_solve(Q)
    lambda_arr = theta @ D1 @ np.ones(m)
    epsilon = 1e-12

    load = lambda_arr * s / c
    if load >= 1 - epsilon:
        raise ValueError(f"The load {load} of the system exceeds one")

    # Compute NSF blocks P(k,s) - probability of k arrivals in time s
    # P(0,s) = exp(D0*s)
    P0s = linalg.expm(D0 * s)
    Ptot = P0s.copy()

    # Poisson terms for uniformization
    h = _compute_poisson_terms(lam * s, epsilon)
    Pterms = len(h)

    # Initialize K matrices
    Kold = [np.eye(m) if j == 0 else np.linalg.matrix_power(P0, j) for j in range(Pterms)]

    # Compute P(k,s) for k = 1, 2, ...
    Ps = []
    k = 1
    prob_cum = np.min(np.sum(Ptot, axis=1))

    while prob_cum < 1 - epsilon:
        K = [P1 @ Kold[0]]
        htemp = h[k-1] if k <= len(h) else _poisson_pdf(k, lam * s)
        Psk = htemp * K[0]

        for j in range(1, Pterms):
            K.append(P0 @ K[j-1] + P1 @ Kold[j])
            htemp = htemp * lam * s / (k + j)
            Psk = Psk + htemp * K[j]

        Ps.append(Psk)
        Ptot = Ptot + Psk
        Kold = K
        prob_cum = np.min(np.sum(Ptot, axis=1))
        k += 1

    # Build A matrix: A = [P0s Ps{1} Ps{2} ... ] (MATLAB: zeros(m, max(c+1,k)*m))
    num_blocks = max(c + 1, 1 + len(Ps))
    A = np.zeros((m, m * num_blocks))
    A[:, :m] = P0s
    for i, Psk in enumerate(Ps):
        A[:, (i+1)*m:(i+2)*m] = Psk

    # Compute G using NSF-GHT algorithm
    G = _nsf_ght(A, c, max_num_it=10000, verbose=verbose)

    # Compute stationary distribution pi (Q-MAM NSF_pi -> MG1_pi Ramaswami recursion)
    pi = _nsf_pi(None, A, G, max_num_comp=max_num_comp, verbose=verbose)

    # Queue length distribution
    num_levels = pi.shape[0] // m
    ql = np.zeros(num_levels)
    for i in range(num_levels):
        ql[i] = np.sum(pi[i*m:(i+1)*m])

    # Mean queue length
    mean_ql = np.sum(np.arange(len(ql)) * ql)

    # Waiting time distribution W(t) for t = {0, s, 2s, ...}
    w = []
    w0 = np.sum(pi[:min(c*m, len(pi))])
    w.append(w0)

    wt_accum = w0
    i = 2
    while wt_accum < 1 - 1e-10 and i * m * c < len(pi):
        start_idx = (i-1) * m * c
        end_idx = min(i * m * c, len(pi))
        w_level = w[-1] + np.sum(pi[start_idx:end_idx])
        w.append(w_level)
        wt_accum = w_level
        i += 1

    w = np.array(w)

    # Waiting time distribution at t = {tau, s+tau, 2s+tau, ...}, tau = step*s/numSteps
    # for step = 1,...,numSteps-1 (Q_CT_MAP_D_C.m, NumSteps option)
    num_steps = int(np.floor(num_steps))
    if num_steps > 1:
        w_rows = [w]
        n_w = len(w)
        num_blocks_pi = len(pi) // m
        for step in range(1, num_steps):
            tau = step * s / num_steps
            h_tau = _compute_poisson_terms(lam * tau, epsilon)
            Pterms_tau = len(h_tau)
            Kold = [np.linalg.matrix_power(P0, j) for j in range(Pterms_tau)]
            P0tau = linalg.expm(D0 * tau)
            Ptot_tau = P0tau.copy()
            Ptau = []
            k = 1
            prob_cum = np.min(np.sum(Ptot_tau, axis=1))
            while prob_cum < 1 - epsilon:
                K = [P1 @ Kold[0]]
                htemp = _poisson_pdf(k, lam * tau) if k > Pterms_tau else h_tau[k - 1]
                Ptauk = htemp * K[0]
                for j in range(1, Pterms_tau):
                    K.append(P0 @ K[j - 1] + P1 @ Kold[j])
                    htemp = htemp * lam * tau / (k + j)
                    Ptauk = Ptauk + htemp * K[j]
                Ptau.append(Ptauk)
                Ptot_tau = Ptot_tau + Ptauk
                Kold = K
                prob_cum = np.min(np.sum(Ptot_tau, axis=1))
                k += 1
            Kmax = len(Ptau)
            # vectors g (h in Neuts)
            sum_pi = pi[:m].copy()
            transP0tau = P0tau.T
            g = np.zeros((num_blocks_pi, m))
            g[0, :] = np.linalg.solve(transP0tau, sum_pi)
            i = 2
            while np.sum(g[i - 2, :]) < wt_accum and i <= num_blocks_pi:
                sum_pi = sum_pi + pi[(i - 1) * m:i * m]
                Kstart = max(0, i - 1 - Kmax)
                sumG = g[Kstart, :] @ Ptau[i - 2 - Kstart]
                for kk in range(Kstart + 2, i):
                    sumG = sumG + g[kk - 1, :] @ Ptau[i - kk - 1]
                g[i - 1, :] = np.linalg.solve(transP0tau, sum_pi - sumG)
                i += 1
            g[i - 1:num_blocks_pi, :] = np.ones((num_blocks_pi - i + 1, 1)) * theta.reshape(1, -1)
            wt = np.zeros(n_w)
            wt[-1] = 1.0
            wt[0] = np.sum(g[c - 1, :])
            for i in range(2, n_w):
                wt[i - 1] = np.sum(g[i * c - 1, :])
            w_rows.append(wt)
        # MATLAB reshape(w,1,[]) is column-major: interleave the sub-step points
        w = np.vstack(w_rows).flatten(order='F')

    # Utilization
    rho = lambda_arr * s / c

    # see _kb/03-api-layer.md for rationale
    mean_wt = max(0.0, mean_ql / lambda_arr - s)

    # Mean sojourn time
    mean_st = mean_wt + s

    return {
        'mean_queue_length': float(mean_ql),
        'mean_waiting_time': float(mean_wt),
        'mean_sojourn_time': float(mean_st),
        'utilization': float(rho),
        'queue_length_dist': ql,
        'waiting_time_dist': w,
        'analyzer': f'Q-MAM:MAP/D/{c}'
    }


def qsys_mapd1(
    D0: np.ndarray,
    D1: np.ndarray,
    s: float,
    max_num_comp: int = 1000,
    num_steps: int = 1
) -> Dict:
    """
    Analyze MAP/D/1 queue (single-server convenience function).

    Args:
        D0: MAP hidden transition matrix.
        D1: MAP arrival transition matrix.
        s: Deterministic service time.
        max_num_comp: Maximum number of queue length components.
        num_steps: Number of waiting time points per interval.

    Returns:
        dict: Performance metrics (see qsys_mapdc).
    """
    return qsys_mapdc(D0, D1, s, 1, max_num_comp, num_steps)


def _compute_poisson_terms(lambda_s: float, epsilon: float) -> np.ndarray:
    """Compute Poisson probability terms for uniformization."""
    terms = []
    h = np.exp(-lambda_s) * lambda_s
    sum_h = h + np.exp(-lambda_s)
    terms.append(h)

    while sum_h < 1 - epsilon:
        next_h = terms[-1] * lambda_s / (len(terms) + 1)
        terms.append(next_h)
        sum_h += next_h

    return np.array(terms)


def _poisson_pdf(k: int, lam: float) -> float:
    """Compute Poisson PDF P(X=k) for parameter lambda."""
    result = np.exp(-lam)
    for i in range(1, k + 1):
        result *= lam / i
    return result


def _nsf_ght(
    A: np.ndarray,
    N: int,
    max_num_it: int = 10000,
    verbose: int = 0
) -> np.ndarray:
    """
    Non-Skip-Free Gail-Hantler-Taylor algorithm for computing G matrix.

    Computes the minimal nonnegative solution to:
    G = C0 + C1*G + C2*G^2 + ... + C_max*G^max

    Args:
        A: Block matrix [A0 A1 A2 ... A_max] with m rows
        N: Skip factor (e.g., c for MAP/D/c)
        max_num_it: Maximum iterations
        verbose: Verbosity level

    Returns:
        G matrix of dimension (m*N) x (m*N)
    """
    m = A.shape[0]
    K = A.shape[1] // m - 1

    # Initialize G = A[:, :m*N]
    G = A[:, :min(m*N, A.shape[1])].copy()
    if G.shape[1] < m * N:
        G_padded = np.zeros((m, m * N))
        G_padded[:, :G.shape[1]] = G
        G = G_padded

    check = 1.0
    numit = 0

    while check > 1e-14 and numit < max_num_it:
        numit += 1
        Gold = G.copy()
        temp = G.copy()

        # G = A[:, :m*N] + A[:, N*m:(N+1)*m] @ G
        AN = A[:, N*m:(N+1)*m] if (N+1)*m <= A.shape[1] else np.zeros((m, m))
        G = A[:, :m*N] + AN @ G

        # For j = N+1 to K
        for j in range(N + 1, K + 1):
            # temp = [zeros(m) temp[:, :(N-1)*m]] + temp[:, (N-1)*m:] @ Gold
            new_temp = np.zeros((m, m * N))
            new_temp[:, m:] = temp[:, :(N-1)*m]
            new_temp += temp[:, (N-1)*m:] @ Gold

            temp = new_temp

            # G = G + A[:, j*m:(j+1)*m] @ temp
            if (j+1)*m <= A.shape[1]:
                Aj = A[:, j*m:(j+1)*m]
                G = G + Aj @ temp

        check = np.max(np.abs(G - Gold))
        if verbose > 0 and numit % verbose == 0:
            print(f"Check after {numit} iterations: {check}")

    if numit == max_num_it and check > 1e-14:
        print(f"Warning: NSF_GHT - Maximum iterations {numit} reached")

    # Expand to full (m*N) x (m*N) if needed
    if N > 1:
        full_G = np.zeros((m * N, m * N))
        full_G[:m, :] = G

        # Compute remaining block rows
        for j in range(2, N + 1):
            prev_row = full_G[(j-2)*m:(j-1)*m, :]
            shifted = np.zeros((m, m * N))
            shifted[:, m:] = prev_row[:, :(N-1)*m]
            mult_part = prev_row[:, (N-1)*m:] @ full_G[:m, :]
            full_G[(j-1)*m:j*m, :] = shifted + mult_part

        G = full_G

    return G


def _stat(A: np.ndarray) -> np.ndarray:
    """Stationary vector of a stochastic matrix (Q-MAM stat.m: K = [0 ... 0 1] / [A-I, e])."""
    A = np.asarray(A, dtype=np.float64)
    S = A.shape[0]
    Bm = np.hstack([A - np.eye(S), np.ones((S, 1))])
    y = np.zeros(S + 1)
    y[-1] = 1.0
    # K = y / Bm  <=>  K @ Bm = y  <=>  Bm.T @ K.T = y.T (least squares, Bm is S x (S+1))
    K, _, _, _ = np.linalg.lstsq(Bm.T, y, rcond=None)
    return K


def _mg1_pi(
    B,
    A: np.ndarray,
    G: np.ndarray,
    max_num_comp: float = 500,
    verbose: int = 0,
    boundary=None,
    input_pi_zero=None
) -> np.ndarray:
    """
    Stationary vector of an M/G/1-type Markov chain (port of Q-MAM MG1_pi.m,
    stable Ramaswami formula).

    Args:
        B: Boundary blocks [B0 B1 ... Bbmax] or None (then Bij = Aj).
        A: Blocks [A0 A1 ... Aamax] (m x m*(amax+1)).
        G: Minimal nonnegative solution of G = A0 + A1 G + A2 G^2 + ...
        max_num_comp: Maximum number of components (default 500).
        verbose: Print accumulated mass every `verbose` steps (default 0).
        boundary: Optional C0 matrix for a more general boundary.
        input_pi_zero: Optional first component pi_0 of the stationary vector.

    Returns:
        Row vector [pi_0 pi_1 pi_2 ...].
    """
    A = np.array(A, dtype=np.float64, copy=True)
    G = np.asarray(G, dtype=np.float64)
    m = A.shape[0]
    dega = A.shape[1] // m - 1

    if B is None or np.size(B) == 0:
        B = None
        mb = m
        degb = dega
        if boundary is not None:
            B = A.copy()
    else:
        B = np.array(B, dtype=np.float64, copy=True)
        mb = B.shape[0]
        if (B.shape[1] - mb) % m != 0:
            raise ValueError('Matrix B has an incorrect number of columns')
        degb = (B.shape[1] - mb) // m

    if boundary is None and mb != m:
        raise ValueError('The Boundary option must be used as dimension of B0 is not identical to A0')
    if boundary is not None:
        boundary = np.asarray(boundary, dtype=np.float64)
        if boundary.shape[0] != m or boundary.shape[1] != mb:
            raise ValueError('The Boundary parameter value has an incorrect dimension')

    # theta, beta, sum_v>=0 Av and sum_v>=k Av G^(v-1) (stored in A)
    sumA = A[:, dega * m:].copy()
    beta = np.sum(sumA, axis=1)
    for i in range(dega - 1, 0, -1):
        sumA = sumA + A[:, i * m:(i + 1) * m]
        A[:, i * m:(i + 1) * m] = A[:, i * m:(i + 1) * m] + A[:, (i + 1) * m:(i + 2) * m] @ G
        beta = beta + np.sum(sumA, axis=1)
    sumA = sumA + A[:, :m]
    theta = _stat(sumA)
    drift = float(theta @ beta)

    if drift >= 1:
        raise ValueError('The Markov chain characterized by A is not positive recurrent')

    def _reduce_B(B):
        sumBB0 = B[:, mb + (degb - 1) * m:].copy()
        Bbeta = np.zeros(mb)
        for i in range(degb - 1, 0, -1):
            Bbeta = Bbeta + np.sum(sumBB0, axis=1)
            sumBB0 = sumBB0 + B[:, mb + (i - 1) * m:mb + i * m]
            B[:, mb + (i - 1) * m:mb + i * m] = (B[:, mb + (i - 1) * m:mb + i * m]
                                                 + B[:, mb + i * m:mb + (i + 1) * m] @ G)
        return sumBB0, Bbeta

    if input_pi_zero is None:
        g = _stat(G)
        if B is None:
            pi0 = (1 - drift) * g
        else:
            sumBB0, Bbeta = _reduce_B(B)
            if boundary is None:
                Kmat = B[:, :mb] + B[:, mb:mb + m] @ G
            else:
                L = np.linalg.solve(np.eye(m) - A[:, m:2 * m], boundary)
                Kmat = B[:, :mb] + B[:, mb:mb + m] @ L
            kappa = _stat(Kmat)
            temp = np.linalg.solve(np.eye(m) - sumA - np.outer(np.ones(m) - beta, g), np.ones(m))
            psi1 = (np.eye(m) - A[:, :m] - A[:, m:2 * m]) @ temp + np.sum(A[:, :m], axis=1) / (1 - drift)
            psi2 = np.ones(mb) + (sumBB0 - B[:, mb:mb + m]) @ temp + Bbeta / (1 - drift)
            tildekappa1 = psi2 + B[:, mb:mb + m] @ np.linalg.solve(np.eye(m) - A[:, m:2 * m], psi1)
            pi0 = kappa / float(kappa @ tildekappa1)
    else:
        if B is not None:
            _reduce_B(B)
        pi0 = np.asarray(input_pi_zero, dtype=np.float64).reshape(-1)

    numit = 1
    sumpi = float(np.sum(pi0))
    pi_rows = []

    # Stable Ramaswami formula
    invbarA1 = np.linalg.inv(np.eye(m) - A[:, m:2 * m])
    while sumpi < 1 - 1e-10 and numit < max_num_comp:
        if numit <= degb:
            if B is None:
                row = pi0 @ A[:, numit * mb:(numit + 1) * mb]
            else:
                row = pi0 @ B[:, mb + (numit - 1) * m:mb + numit * m]
        else:
            row = np.zeros(m)
        for j in range(1, min(numit - 1, dega - 1) + 1):
            row = row + pi_rows[numit - j - 1] @ A[:, (j + 1) * m:(j + 2) * m]
        row = row @ invbarA1
        sumpi += float(np.sum(row))
        pi_rows.append(row)
        if verbose > 0 and numit % verbose == 0:
            print(f"Accumulated mass of the first {numit} (reblocked) components: {sumpi}")
        numit += 1

    pi = np.concatenate([pi0] + pi_rows) if pi_rows else pi0.copy()
    if numit == max_num_comp:
        print(f"Warning: MG1_pi - Maximum Number of Components {numit} reached")
    return pi


def _nsf_pi(
    B,
    A: np.ndarray,
    G: np.ndarray,
    max_num_comp: float = 500,
    verbose: int = 0,
    first_block_row: bool = False
) -> np.ndarray:
    """
    Stationary vector of a Non-Skip-Free Markov chain (port of Q-MAM NSF_pi.m).

    Args:
        B: Boundary blocks (N*m x m*(bmax+1)) or None for the homogeneous
           M/G/1-type chain with Bij = Aj.
        A: Block matrix [A0 A1 ... A_max] (m rows).
        G: G matrix from NSF-GHT ((m*N) x (m*N), or first block row only
           when first_block_row=True).
        max_num_comp: Maximum number of components (default 500).
        verbose: Verbosity level.
        first_block_row: Only the first block row of G is given.

    Returns:
        Stationary distribution vector (row), in reblocked components of size m*N.
    """
    A = np.asarray(A, dtype=np.float64)
    G = np.array(G, dtype=np.float64, copy=True)
    m = A.shape[0]
    K = A.shape[1] // m - 1
    N = G.shape[1] // m

    if first_block_row:
        full_G = np.zeros((N * m, N * m))
        full_G[:m, :] = G[:m, :]
        for j in range(2, N + 1):
            prev_row = full_G[(j - 2) * m:(j - 1) * m, :]
            shifted = np.zeros((m, m * N))
            shifted[:, m:] = prev_row[:, :(N - 1) * m]
            full_G[(j - 1) * m:j * m, :] = shifted + prev_row[:, (N - 1) * m:] @ full_G[:m, :]
        G = full_G

    # construct reblocked Ci matrices
    extra_blocks_C = N - 1 - ((K - 1) % N)
    C = np.zeros((N * m, m * (N - 1) + A.shape[1] + m * extra_blocks_C))
    C[:m, :(K + 1) * m] = A
    for i in range(1, N):
        C[i * m:(i + 1) * m, i * m:(i + K + 1) * m] = A

    if B is not None and np.size(B) > 0:
        B = np.asarray(B, dtype=np.float64)
        extra_blocks_B = N - 1 - (K % N)
        B = np.hstack([B, np.zeros((N * m, m * extra_blocks_B))])
        return _mg1_pi(B, C, G, max_num_comp=max_num_comp / N, verbose=verbose)

    first_row_sums_G = np.zeros((m, N * m))
    first_row_sums_G[:, :m] = G[:m, :m]
    for i in range(2, N + 1):
        first_row_sums_G[:, (i - 1) * m:i * m] = (first_row_sums_G[:, (i - 2) * m:(i - 1) * m]
                                                  + G[:m, (i - 1) * m:i * m])
    ghat = _stat(first_row_sums_G[:, (N - 1) * m:])
    pi0 = ghat @ G[:m, :]
    # to normalize pi0 we need to compute the first m components of mu1
    g = ghat @ first_row_sums_G
    mN = m * N
    beta = np.zeros(mN)
    # beta = Cmax e + (Cmax + Cmax-1) e + ... (Cmax + ... + C1) e
    CSum = np.zeros((mN, mN))
    for i in range(C.shape[1] // mN, 1, -1):
        CSum = CSum + C[:, (i - 1) * mN:i * mN]
        beta = beta + np.sum(CSum, axis=1)
    CSum = CSum + C[:, :mN]
    temp = np.linalg.solve(np.eye(mN) - CSum + np.outer(np.ones(mN) - beta, g), np.ones(mN))
    temp = (np.hstack([np.eye(m), np.zeros((m, (N - 1) * m))]) - G[:m, :] + np.outer(np.ones(m), g)) @ temp
    pi0 = pi0 / float(ghat @ temp)
    # compute B matrices of M/G/1
    B = np.kron(np.ones((N, 1)), A)
    extra_blocks_B = N - 1 - (K % N)
    B = np.hstack([B, np.zeros((N * m, m * extra_blocks_B))])
    return _mg1_pi(B, C, G, max_num_comp=max_num_comp / N, verbose=verbose, input_pi_zero=pi0)

"""
Multichain Convolution Algorithm for class-dependent (cdscaling) / FES Models.

Implements the convolution algorithm of Sauer (1983), Section 5.2,
"Computational Algorithms for State-Dependent Queueing Networks",
ACM TOCS, Vol. 1, No. 1, pp. 67-92.

Computes G(N) = (X_1 * X_2 * ... * X_M)(N) where X_m(n) is the
station factor at population vector n, and * denotes the multivariate
discrete convolution.

References:
    Original MATLAB: matlab/src/api/pfqn/pfqn_conv.m
    Original MATLAB: matlab/src/solvers/NC/solver_nc_conv.m
"""

import numpy as np
from typing import Optional, List, Tuple
from scipy.special import gammaln

from ..io.logging import line_warning
from line_solver.api.io.errors import LineUnsupportedError


def _pfqn_strides(N: np.ndarray) -> np.ndarray:
    """Precompute linear-index strides for population lattice 0..N."""
    R = len(N)
    if R <= 1:
        return np.ones(R, dtype=int)
    strides = np.ones(R, dtype=int)
    for r in range(1, R):
        strides[r] = strides[r - 1] * (int(N[r - 1]) + 1)
    return strides


def _hashpop(n: np.ndarray, N: np.ndarray) -> int:
    """Map population vector to linear index (0-based)."""
    idx = 0
    prod = 1
    for r in range(len(N)):
        idx += prod * int(n[r])
        prod *= int(N[r]) + 1
    return idx


def _cd_peak_scaling(beta, NK: np.ndarray, K: int) -> float:
    """
    Peak of the class-dependence callable over the reachable population lattice
    0 <= n[r] <= NK[r]. beta returns either a scalar (shared by every class) or
    a length-K vector, so the peak is taken over both the states and the
    classes: utilization is a per-station quantity, so the whole station shares
    one normalizer, as it does for max(lldscaling[ist, :]).
    """
    bmax = 0.0
    n = _pprod_init(NK)
    while n[0] >= 0:
        if int(np.sum(n)) > 0:
            v = np.atleast_1d(np.asarray(beta(n), dtype=float)).flatten()
            v = v[np.isfinite(v)]
            if v.size > 0:
                bmax = max(bmax, float(np.max(v)))
        n = _pprod_next(n, NK)
    return bmax


def _check_conv_product_form(Xm: np.ndarray, Lrow: np.ndarray, N: np.ndarray, cdh, ist: int) -> None:
    """Refuse a class/joint scaling under which the station factor depends on the path (pfqn_conv.m).

    The recursion walks each population vector along its FIRST busy class; the result is the station's
    product-form factor only if every other class gives the same value, i.e. if the scaled rates satisfy
    Kolmogorov's criterion. A joint scaling such as eta(n) = min(n_A, c) does not (it is zero whenever no
    class-A job is present), and class B alone was then never served: QLen 0 with Tput 2.
    """
    R = len(N)
    n = _pprod_init(N)
    while n[0] >= 0:
        tot = float(np.sum(n))
        if tot > 0:
            idx = _hashpop(n, N)
            bval = np.atleast_1d(np.asarray(cdh(n), dtype=float))
            for r in range(R):
                if n[r] > 0 and Lrow[r] > 0:
                    beta = float(bval[r]) if bval.size > 1 else float(bval[0])
                    if not beta > 0:
                        raise LineUnsupportedError(
                            "The class/joint dependence at station %d stops class %d in the population %s (zero "
                            "rate): the network has no product form, so the normalizing constant does not apply. "
                            "Use SolverCTMC, SolverSSA or SolverLDES." % (ist + 1, r + 1, list(map(int, n))),
                            error_id='LINE:unsupported:ClassDependence')
                    nr = float(n[r])
                    n[r] -= 1
                    idxp = _hashpop(n, N)
                    n[r] += 1
                    cand = (tot / nr) * (Lrow[r] / beta) * Xm[idxp]
                    if abs(cand - Xm[idx]) > 1e-8 * max(abs(Xm[idx]), np.finfo(float).tiny):
                        raise LineUnsupportedError(
                            "The class/joint dependence at station %d does not satisfy Kolmogorov's criterion "
                            "(population %s): the network has no product form, so the normalizing constant does "
                            "not apply. Use SolverCTMC, SolverSSA or SolverLDES." % (ist + 1, list(map(int, n))),
                            error_id='LINE:unsupported:ClassDependence')
        n = _pprod_next(n, N)


def _pprod_init(N: np.ndarray) -> np.ndarray:
    """Initialize population vector enumeration."""
    return np.zeros(len(N), dtype=int)


def _pprod_next(n: np.ndarray, N: np.ndarray) -> np.ndarray:
    """Advance to next population vector. Returns n[0]=-1 when done."""
    R = len(N)
    if np.all(n == N):
        return -np.ones(R, dtype=int)
    s = R - 1
    while s >= 0 and n[s] == N[s]:
        n[s] = 0
        s -= 1
    if s >= 0:
        n[s] += 1
    return n


def _fz(Z: np.ndarray, n: np.ndarray) -> float:
    """Delay server unnormalized probability factor.

    F = (Z[0]^n[0] / n[0]!) * ... * (Z[R-1]^n[R-1] / n[R-1]!)
    """
    if np.sum(n) == 0:
        return 1.0
    log_f = 0.0
    for r in range(len(n)):
        if Z[r] > 0:
            log_f += np.log(Z[r]) * n[r]
            log_f -= gammaln(1 + n[r])
        elif n[r] > 0:
            return 0.0
    return np.exp(log_f)


def _pfqn_conv_table(
    L: np.ndarray,
    N: np.ndarray,
    Z: Optional[np.ndarray] = None,
    cdscaling: Optional[List] = None,
) -> np.ndarray:
    """Compute the full convolution DP table G_curr[0..prod(N+1)-1] on lattice 0..N."""
    L = np.atleast_2d(L)
    M, R = L.shape
    N = np.asarray(N, dtype=int).flatten()
    strides = _pfqn_strides(N)

    if Z is None:
        Z = np.zeros(R)
    else:
        Z = np.asarray(Z).flatten()

    if cdscaling is None:
        cdscaling = [None] * M

    # Total state space size
    state_space_size = int(np.prod(N + 1))

    # Identify which stations carry a class-dependence function
    is_cd = [ist < len(cdscaling) and cdscaling[ist] is not None for ist in range(M)]

    # --- Precompute X_m(n) tables for class-dependent stations ---
    Xm = [None] * M
    for ist in range(M):
        if is_cd[ist]:
            Xm[ist] = np.zeros(state_space_size)
            Xm[ist][0] = 1.0  # X_m(0) = 1

            n = _pprod_init(N)
            while n[0] >= 0:
                idx = int(np.dot(n, strides))
                if np.sum(n) == 0:
                    Xm[ist][idx] = 1.0
                else:
                    for r in range(R):
                        if n[r] > 0:
                            # see _kb/03-api-layer.md for rationale
                            bval = np.atleast_1d(
                                np.asarray(cdscaling[ist](n), dtype=float))
                            beta = float(bval[r]) if bval.size > 1 else float(bval[0])

                            # see _kb/03-api-layer.md for rationale
                            tot = float(np.sum(n))
                            nr = float(n[r])
                            idx_prev = idx - int(strides[r])
                            if beta > 0:
                                Xm[ist][idx] = (tot / nr) * (L[ist, r] / beta) * Xm[ist][idx_prev]
                            else:
                                Xm[ist][idx] = 0.0
                            break
                n = _pprod_next(n, N)
            _check_conv_product_form(Xm[ist], L[ist, :], N, cdscaling[ist], ist)

    # --- Convolution ---
    G_curr = np.zeros(state_space_size)

    # Initialize G_0(n) = F_Z(n)
    n = _pprod_init(N)
    while n[0] >= 0:
        idx = int(np.dot(n, strides))
        G_curr[idx] = _fz(Z, n)
        n = _pprod_next(n, N)

    # Convolve one station at a time
    for ist in range(M):
        if is_cd[ist]:
            # class-dependent station: direct convolution sum
            G_old = G_curr.copy()
            G_curr = np.zeros(state_space_size)

            n = _pprod_init(N)
            while n[0] >= 0:
                idx_n = int(np.dot(n, strides))
                conv_sum = 0.0

                # Inner loop: enumerate all i from 0 to n
                i = _pprod_init(n)
                while i[0] >= 0:
                    idx_i = int(np.dot(i, strides))
                    idx_nmi = idx_n - idx_i
                    conv_sum += Xm[ist][idx_i] * G_old[idx_nmi]
                    i = _pprod_next(i, n)

                G_curr[idx_n] = conv_sum
                n = _pprod_next(n, N)
        else:
            # LI station: efficient recurrence
            n = _pprod_init(N)
            while n[0] >= 0:
                idx_n = int(np.dot(n, strides))
                for r in range(R):
                    if n[r] >= 1:
                        idx_n1r = idx_n - int(strides[r])
                        G_curr[idx_n] += L[ist, r] * G_curr[idx_n1r]
                n = _pprod_next(n, N)

    return G_curr


def pfqn_conv(
    L: np.ndarray,
    N: np.ndarray,
    Z: Optional[np.ndarray] = None,
    cdscaling: Optional[List] = None,
) -> Tuple[float, float]:
    """Multichain convolution for closed networks with class-dependent rates.

    Implements the convolution algorithm of Sauer (1983), Section 5.2. For
    class-dependent stations the station factor is built by eq. (40),

        X_m(n) = (u_km / mu_km(n)) * X_m(n - e_k),   X_m(0) = 1

    where mu_km(n) = (n_k/|n|) * beta_{m,k}(n) and beta is the DIMENSIONLESS
    class-dependent demand scaling supplied by the class-dependence handle:
    cdscaling[m] is a callable of the per-class population vector n at station m
    returning either a scalar (chain-independent) or a length-R array of
    per-class rates. Any saturation/cutoff is applied inside the handle.

    Args:
        L: Service demand matrix (M x R)
        N: Population vector (1 x R), must be finite
        Z: Think time vector (1 x R)
        cdscaling: List of M class-dependence callables beta_m(n); a None entry
            denotes a load-independent station

    Returns:
        (G, lG) where G is the normalizing constant and lG = log(G)
    """
    G_curr = _pfqn_conv_table(L, N, Z, cdscaling)
    G = G_curr[-1]  # G(N) is at the last index
    lG = np.log(G) if G > 0 else -np.inf
    return G, lG


def solver_nc_conv(sn, options=None):
    """NC solver using convolution for class-dependent/FES models.

    Port of MATLAB solver_nc_conv.m.

    Args:
        sn: NetworkStruct
        options: Solver options

    Returns:
        SolverNCReturn with Q, U, R, T, X, lG, etc.
    """
    from ..solvers.nc.handler import SolverNCReturn
    import time
    start_time = time.time()

    from ..sn import sn_get_demands_chain, sn_deaggregate_chain_results

    M = sn.nstations
    nservers = sn.nservers.flatten()

    # The convolution runs on CHAINS, not classes: a class-switching model splits
    # one circulating population across several classes, so sn.njobs has zeros in
    # the classes that hold no reference jobs and the class-level recursion
    # charges those stations nothing at all. Every other closed NC and MVA path
    # aggregates the same way and deaggregates at the end.
    chain_result = sn_get_demands_chain(sn)
    Lchain = chain_result.Lchain
    STchain = chain_result.STchain
    Vchain = chain_result.Vchain
    alpha = chain_result.alpha
    Nchain = np.asarray(chain_result.Nchain, dtype=float).flatten()
    K = sn.nchains
    # Sauer's recursion lives on the CLOSED population lattice, so an open chain
    # has no NK to round to: np.rint(inf).astype(int) is INT_MIN and pfqn_conv
    # then fails with "negative dimensions are not allowed". Class- and
    # joint-dependent rates divert EVERY method here, so this is where "class
    # dependence is closed-only" has to be said; twin of the guard in
    # cpp/include/line/solvers/nc/solver_nc_conv.h.
    if np.any(np.isinf(Nchain)):
        raise LineUnsupportedError(
            "solver_nc_conv: the multichain convolution requires a closed queueing "
            "network; this model has an open class"
        , error_id='LINE:unsupported:OpenClass')
    NK = np.rint(Nchain).astype(int)
    Ldemand = Lchain

    # Separate delay and queue stations
    is_delay = np.isinf(nservers)
    delay_idx = np.where(is_delay)[0]
    queue_idx = np.where(~is_delay)[0]
    n_queues = len(queue_idx)

    # Z: total delay demand per class
    Z_conv = np.zeros(K)
    for ist in delay_idx:
        Z_conv += Ldemand[ist, :]

    # L_conv: demands for queue stations only
    L_conv = Ldemand[queue_idx, :]

    # see _kb/03-api-layer.md for rationale
    cdscaling_conv = [None] * n_queues
    cd = getattr(sn, 'cdscaling', None)
    if cd is not None and len(cd) > 0:
        for qi in range(n_queues):
            ist = queue_idx[qi]
            if ist < len(cd) and cd[ist] is not None:
                cdscaling_conv[qi] = cd[ist]
    # Fold joint-dependence handles (sn.jdscaling, non-product-form eta_i) into
    # the same per-station handle used by the convolution recursion; cd and jd
    # are evaluated identically. When only one is present the product reproduces
    # the single-mechanism case (the other is treated as absent).
    jd = getattr(sn, 'jdscaling', None)
    if jd is not None and len(jd) > 0:
        for qi in range(n_queues):
            ist = queue_idx[qi]
            if ist < len(jd) and jd[ist] is not None:
                jd_h = jd[ist]
                cd_h = cdscaling_conv[qi]
                if cd_h is None:
                    cdscaling_conv[qi] = jd_h
                else:
                    cdscaling_conv[qi] = (lambda cf, jf: (lambda n: np.asarray(cf(n), dtype=float) * np.asarray(jf(n), dtype=float)))(cd_h, jd_h)

    # Compute full G table on 0..NK once
    strides = _pfqn_strides(NK)
    G_table = _pfqn_conv_table(L_conv, NK, Z_conv, cdscaling_conv)
    G_N = G_table[-1]
    lG = np.log(G_N) if G_N > 0 else -np.inf

    # Compute G(N - e_k) for each class -> throughput directly from G_table
    XN = np.zeros(K)
    if G_N > 0:
        last_idx = len(G_table) - 1
        for k in range(K):
            if NK[k] > 0:
                G_Nk = G_table[last_idx - int(strides[k])]
                XN[k] = G_Nk / G_N

    # Per-station throughput
    TN = Vchain * XN[np.newaxis, :]

    # Queue lengths
    QN = np.zeros((M, K))

    # Delay stations: Q = L * X
    for ist in delay_idx:
        for k in range(K):
            QN[ist, k] = Ldemand[ist, k] * XN[k]

    # Queue stations: use marginal distribution
    state_space_size = int(np.prod(NK + 1))

    for qi in range(n_queues):
        ist = queue_idx[qi]

        # Build X_m(n) for this station
        Xm_qi = np.zeros(state_space_size)
        Xm_qi[0] = 1.0
        is_cd_station = cdscaling_conv[qi] is not None

        n = _pprod_init(NK)
        while n[0] >= 0:
            idx = int(np.dot(n, strides))
            if np.sum(n) > 0:
                if is_cd_station:
                    for r in range(K):
                        if n[r] > 0:
                            # see _kb/03-api-layer.md for rationale
                            bval = np.atleast_1d(
                                np.asarray(cdscaling_conv[qi](n), dtype=float))
                            beta = float(bval[r]) if bval.size > 1 else float(bval[0])
                            # X_m(n) = (|n|/n_r) * (L/beta) * X_m(n-e_r); at
                            # beta=1 this is the LI multinomial recurrence.
                            tot = float(np.sum(n))
                            nr = float(n[r])
                            idx_prev = idx - int(strides[r])
                            if beta > 0:
                                Xm_qi[idx] = (tot / nr) * (L_conv[qi, r] / beta) * Xm_qi[idx_prev]
                            break
                else:
                    for r in range(K):
                        if n[r] > 0:
                            idx_prev = idx - int(strides[r])
                            Xm_qi[idx] += L_conv[qi, r] * Xm_qi[idx_prev]
            n = _pprod_next(n, NK)

        # Build complement: all stations except qi, and compute its full DP table ONCE
        L_comp = np.delete(L_conv, qi, axis=0)
        cd_comp = [cdscaling_conv[j] for j in range(n_queues) if j != qi]
        G_comp_table = _pfqn_conv_table(L_comp, NK, Z_conv, cd_comp)

        # Compute Q_m_k using marginal
        if G_N > 0:
            last_idx = state_space_size - 1
            n = _pprod_init(NK)
            while n[0] >= 0:
                if np.any(n > 0):
                    idx = int(np.dot(n, strides))
                    G_comp = G_comp_table[last_idx - idx]
                    prob = Xm_qi[idx] * G_comp / G_N
                    for k in range(K):
                        QN[ist, k] += n[k] * prob
                n = _pprod_next(n, NK)

    # Remaining metrics. RN is the PER-VISIT response time Qchain/Tchain: the
    # deaggregation below multiplies the visit ratio back in, so dividing by
    # Xchain would count it twice
    with np.errstate(divide='ignore', invalid='ignore'):
        RN = np.where(TN > 0, QN / TN, 0.0)

    UN = TN * STchain

    # see _kb/03-api-layer.md for rationale. Effective peak = product of the
    # class- and joint-dependence peaks declared at the station (missing = 1);
    # a jd-only station has NaN in cdscalingpeak, so guard each contribution.
    cd = getattr(sn, 'cdscaling', None)
    jd = getattr(sn, 'jdscaling', None)
    chains = np.atleast_2d(np.asarray(sn.chains, dtype=float))
    for qi in range(n_queues):
        if cdscaling_conv[qi] is None:
            continue
        ist = queue_idx[qi]
        has_cd_st = cd is not None and ist < len(cd) and cd[ist] is not None
        has_jd_st = jd is not None and ist < len(jd) and jd[ist] is not None
        for c in range(K):
            # The peaks are declared per class, so the chain takes the largest
            # peak among its classes: utilization is a per-station quantity with
            # one normalizer.
            inchain = np.where(chains[c, :] > 0)[0]
            bmax = 1.0
            has_peak = False
            if has_cd_st:
                bmax *= float(np.max(sn.cdscalingpeak[ist, inchain])); has_peak = True
            if has_jd_st:
                bmax *= float(np.max(sn.jdscalingpeak[ist, inchain])); has_peak = True
            if has_peak and bmax > 0:
                UN[ist, c] = UN[ist, c] / bmax

    # Deaggregate the chain solution onto the classes
    deagg = sn_deaggregate_chain_results(sn, Lchain, None, STchain, Vchain, alpha,
                                         None, UN, RN, TN, None, XN.reshape(1, -1))
    runtime = time.time() - start_time

    result = SolverNCReturn(
        Q=deagg.Q,
        U=deagg.U,
        R=deagg.R,
        T=deagg.T,
        nchains=K,
        X=np.asarray(deagg.X).reshape(1, -1),
        lG=lG,
        STeff=np.zeros((M, sn.nclasses)),
        it=1,
        runtime=runtime,
        method='conv',
    )
    return result

"""
Probability computation methods for MVA solver.

Implements four core probability methods matching MATLAB @SolverMVA:
- getProbAggr: Probability of current per-class job distribution
- getProbMarg: Marginal queue-length distribution
- getProbSysAggr: Joint system state probability
- getProbNormConstAggr: Log normalizing constant for closed networks

Uses binomial approximation (Schmidt 1997) for efficient computation with
caching to avoid recomputation.
"""

import numpy as np
from typing import Tuple, Optional, Dict
from ...sn import NetworkStruct
from ...io.errors import LineUnsupportedError
from ..common import (
    schmidt_binomial_prob_aggr,
    schmidt_binomial_prob_marg,
    schmidt_binomial_prob_sys,
    ProbabilityResults,
    SolverResults,
)


def get_prob_aggr(
    sn: NetworkStruct,
    result: SolverResults,
    ist: int,
    method: str = "binomial_approx",
) -> Tuple[float, float]:
    """
    Compute probability of current per-class job distribution at a station.

    Returns P(n_1, ..., n_K at station i) where n_r is the number of
    class-r jobs, computed using the specified approximation method.

    Algorithm:
        Binomial approximation: For each class r, jobs are independently
        distributed with probability p_r = Q[i,r] / N[r].

        P(n_1,...,n_K) = ∏_r Binomial(N[r], p_r, n_r)

    Args:
        sn: Network structure with state information
        result: Solver results containing mean queue lengths Q[i,r]
        ist: Station index (1-based, as used by MATLAB)
        method: The solver's method. Any value other than 'exact' selects
            the binomial approximation; 'exact' on a closed model returns the
            exact product-form marginal F_i(n_i) G_{-i}(N - n_i) / G(N), as
            getProbAggr.m evaluates it through solver_nc_margaggr.

    Returns:
        (log_prob, prob): Tuple of log probability and probability value
        - log_prob: Natural logarithm (for numerical stability)
        - prob: Actual probability (may underflow to 0)

    Raises:
        ValueError: If result.Q is not computed or station index invalid

    Notes:
        - Results are cached to avoid recomputation
        - 1-based station index (MATLAB compatibility)
        - Requires sn.state to contain current state information
    """
    if result.Q is None:
        raise ValueError("Mean queue lengths (Q) not computed. Call runAnalyzer() first.")

    if ist < 1 or ist > sn.nstations:
        raise ValueError(f"Invalid station index {ist}. Must be in [1, {sn.nstations}]")

    exact_closed = (method == 'exact'
                    and np.all(np.isfinite(np.asarray(sn.njobs, dtype=float))))

    # Check cache first
    if result.prob and result.prob.has_cached_aggr(ist, method):
        return result.prob.get_cached_aggr(ist, method)

    # Convert to 0-based indexing
    i = ist - 1
    K = sn.nclasses

    # Extract current state at this station
    if sn.state is None or len(sn.state) == 0:
        raise ValueError("Network state not available. Cannot compute probabilities.")

    # sn.state canonical form: list of per-stateful-node state vectors
    # (buffer|phases|vars). Decode the per-class counts via toMarginal, as
    # the CTMC probability accessors do. Legacy ndarray forms kept below.
    nir = np.zeros(K)
    if isinstance(sn.state, (list, tuple)):
        ind = i
        if getattr(sn, 'stationToNode', None) is not None:
            ind = int(np.asarray(sn.stationToNode).flatten()[i])
        isf = ind
        if getattr(sn, 'nodeToStateful', None) is not None:
            isf = int(np.asarray(sn.nodeToStateful).flatten()[ind])
        state_i = np.atleast_2d(np.asarray(sn.state[isf], dtype=float))
        from ...state.marginal import toMarginal
        _, nir_m, _, _ = toMarginal(sn, ind, state_i)
        nir = np.asarray(nir_m).reshape(-1)[:K].copy()
    elif isinstance(sn.state, np.ndarray):
        if sn.state.ndim == 1:
            # Flat state representation (need station mapping)
            if len(sn.state) >= K:
                nir = sn.state[:K].copy()
        elif sn.state.ndim == 2:
            # State is (M x K) matrix
            nir = sn.state[i, :].copy()

    # Get population vector
    N = np.zeros(K)
    for r in range(K):
        N[r] = sn.njobs[r] if r < len(sn.njobs) else 0

    if exact_closed:
        # The exact product-form marginal, Pr[n_i] = F_i(n_i) G_{-i}(N - n_i) / G(N),
        # a ratio of normalizing constants, as getProbAggr.m takes it from
        # solver_nc_margaggr under SolverNC's 'exact' method.
        log_prob = _exact_log_prob_aggr(sn, i, nir)
        prob = float(np.exp(log_prob)) if np.isfinite(log_prob) else 0.0
        if result.prob is None:
            result.prob = ProbabilityResults()
        result.prob.cache_aggr(ist, method, log_prob, prob)
        return log_prob, prob

    # Compute probability: the closed classes' binomials, plus the open classes'
    # product-form terms at this station when the model is mixed.
    log_prob, prob = schmidt_binomial_prob_aggr(result.Q, N, nir, i)
    open_classes = [r for r in range(K) if not np.isfinite(N[r])]
    if open_classes and np.isfinite(log_prob):
        log_prob += _open_prob_aggr_terms(sn, result, i, nir, open_classes)
        prob = float(np.exp(log_prob)) if np.isfinite(log_prob) else 0.0

    # Cache result
    if result.prob is None:
        result.prob = ProbabilityResults()
    result.prob.cache_aggr(ist, method, log_prob, prob)

    return log_prob, prob


def get_prob_marg(
    sn: NetworkStruct,
    result: SolverResults,
    ist: int,
    jobclass: int,
    state_m: Optional[np.ndarray] = None,
    method: str = "binomial_approx",
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute marginal queue-length distribution for a single class at a station.

    Returns P(n | station i, class r) for n = 0, 1, ..., N[r].

    Algorithm:
        Using binomial approximation with parameter p_r = Q[i,r] / N[r]:
        P(n) = Binomial(N[r], p_r, n) = C(N[r],n) * p_r^n * (1-p_r)^(N[r]-n)

    Args:
        sn: Network structure
        result: Solver results with mean queue lengths
        ist: Station index (1-based)
        jobclass: Job class index (1-based)
        state_m: Optional state values (for future extensions)
        method: The solver's method. getProbMarg.m answers 'exact' with the
            same binomial, after refusing a multiserver station
            (LINE:unsupported:MultiServer), so only that refusal differs.

    Returns:
        (states, probs): Tuple of:
        - states: Array [0, 1, ..., N[r]] of possible job counts
        - probs: Probability distribution P(n) for each state
                Normalized to sum to 1.0

    Raises:
        ValueError: If inputs invalid or Q not computed

    Notes:
        - 1-based indexing for both station and class
        - Probabilities are normalized to sum to exactly 1.0
        - Cache results for efficiency
    """
    if result.Q is None:
        raise ValueError("Mean queue lengths (Q) not computed. Call runAnalyzer() first.")

    if ist < 1 or ist > sn.nstations:
        raise ValueError(f"Invalid station index {ist}. Must be in [1, {sn.nstations}]")

    if jobclass < 1 or jobclass > sn.nclasses:
        raise ValueError(f"Invalid class index {jobclass}. Must be in [1, {sn.nclasses}]")

    # Check cache first
    if result.prob and result.prob.has_marginal(ist, jobclass):
        cached = result.prob.get_marginal(ist, jobclass)
        if cached is not None:
            return cached['states'], cached['probs']

    # Convert to 0-based indexing
    i = ist - 1
    r = jobclass - 1

    # Get population and compute marginal
    N = np.zeros(sn.nclasses)
    for k in range(sn.nclasses):
        N[k] = sn.njobs[k] if k < len(sn.njobs) else 0

    if np.all(np.isfinite(N)):
        if method == 'exact' and np.any(np.asarray(sn.nservers, dtype=float).ravel() != 1):
            raise LineUnsupportedError(
                "MVALDMX exact marginalized probabilities require single-server stations.",
                error_id='LINE:unsupported:MultiServer')
        states, probs = schmidt_binomial_prob_marg(result.Q, N, i, r)
    else:
        states, probs = _open_prob_marg(sn, result, i, r)

    # Cache result
    if result.prob is None:
        result.prob = ProbabilityResults()
    result.prob.set_marginal(ist, jobclass, {'states': states, 'probs': probs})

    return states, probs


def _open_prob_marg(sn, result, i, r):
    """
    Marginal law of class r at station i when the model has open classes.

    Port of the open branch of MATLAB `@SolverMVA/getProbMarg.m`: Poisson with the
    mean queue length at a Delay, the geometric-type multiclass marginal
    (1-rho) rho_r^n / (1-rho+rho_r)^(n+1) at a queueing station (support truncated
    where the tail falls below 1e-10, at most 1000), and P(0) = 1 at a Source.
    """
    from ...sn import SchedStrategy
    from scipy.special import gammaln

    fine_tol = 1e-8
    sched = sn.sched.get(i) if hasattr(sn.sched, 'get') else sn.sched[i]
    Q = np.atleast_2d(result.Q)
    if sched == SchedStrategy.INF:
        lam = float(Q[i, r])
        n_max = max(1, int(np.ceil(lam + 5 * np.sqrt(max(lam, 1.0)))))
        states = np.arange(n_max + 1)
        if lam > 0:
            probs = np.exp(states * np.log(lam) - lam - gammaln(states + 1))
        else:
            probs = (states == 0).astype(float)
        return states, probs
    if sched == SchedStrategy.EXT:
        return np.array([0]), np.array([1.0])
    U = np.atleast_2d(result.U if result.U is not None else np.zeros_like(Q))
    rho_r = float(U[i, r])
    rho_total = min(float(np.nansum(U[i, :])), 1 - fine_tol)
    n_max = 0
    if rho_r > 0 and rho_total < 1:
        ratio = rho_r / (1 - rho_total + rho_r)
        if 0 < ratio < 1:
            n_max = min(max(1, int(np.ceil(-np.log(1e-10) / (-np.log(ratio))))), 1000)
    states = np.arange(n_max + 1)
    if rho_total >= 1 - fine_tol:
        return states, np.zeros(states.size)
    denom = 1 - rho_total + rho_r
    if rho_r > 0:
        logp = np.log(1 - rho_total) + states * np.log(rho_r) - (states + 1) * np.log(denom)
    else:
        logp = np.where(states == 0, np.log(1 - rho_total) - np.log(denom), -np.inf)
    return states, np.exp(logp)


def _open_prob_aggr_terms(sn, result, i, nir, open_classes) -> float:
    """
    The open classes' contribution to log P(state at station i), per the mixed
    branch of `@SolverMVA/getProbAggr.m` and `@SolverFLD/getProbAggr.m`.

    Same laws as `_open_prob_sys_terms`, restricted to one station: Poisson at a
    Delay, multinomial-geometric at a queueing station, nothing at a Source.
    """
    from ...sn import SchedStrategy
    from scipy.special import gammaln

    sched = sn.sched.get(i) if hasattr(sn.sched, 'get') else sn.sched[i]
    if sched == SchedStrategy.EXT:
        return 0.0
    U = np.atleast_2d(result.U if result.U is not None else np.zeros_like(result.Q))
    total = 0.0
    if sched == SchedStrategy.INF:
        for r in open_classes:
            n_r = float(nir[r])
            if result.Q[i, r] > 0:
                total += n_r * np.log(result.Q[i, r]) - result.Q[i, r] - gammaln(n_r + 1)
            elif n_r > 0:
                return -np.inf
        return total
    rho_total = float(np.sum(U[i, open_classes]))
    n_total = float(np.sum([nir[r] for r in open_classes]))
    if not (rho_total < 1.0):
        return -np.inf
    total += np.log(1.0 - rho_total) + gammaln(n_total + 1)
    for r in open_classes:
        n_r = float(nir[r])
        if n_r <= 0:
            continue
        if U[i, r] <= 0:
            return -np.inf
        total += n_r * np.log(U[i, r]) - gammaln(n_r + 1)
    return total


def _open_prob_sys_terms(sn, result, state_matrix, open_classes) -> float:
    """
    The open classes' contribution to log P(system state), per
    `@SolverMVA/getProbSysAggr.m`'s mixed branch.

    A Delay station carries an independent Poisson per open class; a queueing
    station carries the multinomial-geometric product form in its utilizations.
    An EXT (Source) station carries neither: its population is the environment's
    and not the model's.
    """
    from ...sn import SchedStrategy
    from scipy.special import gammaln

    U = np.atleast_2d(result.U if result.U is not None else np.zeros_like(result.Q))
    total = 0.0
    for i in range(int(sn.nstations)):
        sched = sn.sched.get(i) if hasattr(sn.sched, 'get') else sn.sched[i]
        if sched == SchedStrategy.EXT:
            continue
        if sched == SchedStrategy.INF:
            for r in open_classes:
                n_r = float(state_matrix[i, r])
                if result.Q[i, r] > 0:
                    total += n_r * np.log(result.Q[i, r]) - result.Q[i, r] - gammaln(n_r + 1)
                elif n_r > 0:
                    return -np.inf
            continue
        rho_total = float(np.sum(U[i, open_classes]))
        n_total = float(np.sum(state_matrix[i, open_classes]))
        if not (rho_total < 1.0):
            return -np.inf
        total += np.log(1.0 - rho_total) + gammaln(n_total + 1)
        for r in open_classes:
            n_r = float(state_matrix[i, r])
            if n_r <= 0:
                continue
            if U[i, r] <= 0:
                return -np.inf
            total += n_r * np.log(U[i, r]) - gammaln(n_r + 1)
    return total


def get_prob_sys_aggr(
    sn: NetworkStruct,
    result: SolverResults,
    method: str = "binomial_approx",
) -> Tuple[float, float]:
    """
    Compute joint probability of current system state.

    Returns P(n_1^1, ..., n_M^K) where n_i^r is the number of class-r jobs
    at station i, using product of station marginals.

    Algorithm:
        Schmidt's approximation: one multinomial per closed class over the
        stations, log P = sum_r factln(N[r]) + sum_i sum_r [n_i^r
        log(Q[i,r]/N[r]) - factln(n_i^r)], plus the open classes' product-form
        terms per station when the model is mixed.

    Args:
        sn: Network structure with state
        result: Solver results with Q values
        method: The solver's method. Any value other than 'exact' selects
            Schmidt's approximation; 'exact' on a closed model returns the
            exact product-form joint prod_i F_i(n_i) / G(N), as
            getProbSysAggr.m evaluates it through solver_nc_jointaggr.

    Returns:
        (log_prob, prob): Log probability and probability of system state

    Raises:
        ValueError: If Q or state not available

    Notes:
        - Assumes station independence (valid for product-form networks)
        - Cache results for efficiency
    """
    if result.Q is None:
        raise ValueError("Mean queue lengths (Q) not computed. Call runAnalyzer() first.")

    if sn.state is None or len(sn.state) == 0:
        raise ValueError("Network state not available.")

    exact_closed = (method == 'exact'
                    and np.all(np.isfinite(np.asarray(sn.njobs, dtype=float))))

    # Check cache first
    if result.prob and result.prob.sys_aggr_prob is not None:
        if result.prob.computation_method == method:
            log_prob = result.prob.logNormConstAggr  # Use as cached log prob
            prob = result.prob.sys_aggr_prob
            if not np.isnan(log_prob):
                return log_prob, prob

    M = sn.nstations
    K = sn.nclasses
    # THE STATE HAS TO BE DECODED, not hoped for. `sn.state` is canonically a
    # list of per-stateful-node vectors (buffer|phases|vars), and the ndarray
    # branch below only ever matched a legacy (M x K) form -- so on every real
    # model the matrix stayed all zeros and this getter answered for the EMPTY
    # system whatever state the model was in. It is decoded through toMarginal
    # here, exactly as get_prob_aggr does one station at a time.
    state_matrix = np.zeros((M, K))
    if isinstance(sn.state, (list, tuple)):
        from ...state.marginal import toMarginal
        station_to_node = getattr(sn, 'stationToNode', None)
        node_to_stateful = getattr(sn, 'nodeToStateful', None)
        for i in range(M):
            ind = i if station_to_node is None else int(
                np.asarray(station_to_node).flatten()[i])
            isf = ind if node_to_stateful is None else int(
                np.asarray(node_to_stateful).flatten()[ind])
            if isf < 0 or isf >= len(sn.state):
                continue
            state_i = np.atleast_2d(np.asarray(sn.state[isf], dtype=float))
            _, nir_m, _, _ = toMarginal(sn, ind, state_i)
            state_matrix[i, :] = np.asarray(nir_m).reshape(-1)[:K]
    elif isinstance(sn.state, np.ndarray):
        if sn.state.ndim == 2 and sn.state.shape == (M, K):
            state_matrix = sn.state.copy()
        elif sn.state.ndim == 1 and len(sn.state) >= K:
            state_matrix[0, :] = sn.state[:K]

    # Get population
    N = np.array([sn.njobs[r] if r < len(sn.njobs) else 0 for r in range(K)],
                 dtype=float)

    if exact_closed:
        # The exact product-form joint, Pr[n] = prod_i F_i(n_i) / G(N), as
        # getProbSysAggr.m takes it from solver_nc_jointaggr under 'exact'.
        log_prob = _exact_log_prob_sys_aggr(sn, state_matrix)
        prob = float(np.exp(log_prob)) if np.isfinite(log_prob) else 0.0
        if result.prob is None:
            result.prob = ProbabilityResults()
        result.prob.sys_aggr_prob = prob
        result.prob.logNormConstAggr = log_prob
        result.prob.computation_method = method
        return log_prob, prob

    # Compute system probability: the closed classes' multinomial, plus the open
    # classes' product-form contribution per station when the model is mixed.
    log_prob, prob = schmidt_binomial_prob_sys(result.Q, N, state_matrix)
    open_classes = [r for r in range(K) if not np.isfinite(N[r])]
    if open_classes and np.isfinite(log_prob):
        log_prob += _open_prob_sys_terms(sn, result, state_matrix, open_classes)
        prob = float(np.exp(log_prob)) if np.isfinite(log_prob) else 0.0

    # Cache result
    if result.prob is None:
        result.prob = ProbabilityResults()
    result.prob.sys_aggr_prob = prob
    result.prob.logNormConstAggr = log_prob
    result.prob.computation_method = method

    return log_prob, prob


_NCLD_EXACT = {'method': 'exact', 'tol': 1e-6}


def _exact_lG(ctx) -> float:
    """log G(N) of the closed network on the load-dependent lattice ctx.mu, by the exact recursion."""
    from ...pfqn.ncld import pfqn_ncld
    C = ctx.Nchain.size
    return float(pfqn_ncld(ctx.Lchain, ctx.Nchain.reshape(1, -1), np.zeros((1, C)),
                           ctx.mu, dict(_NCLD_EXACT)).lG)


def _exact_log_F(ctx, i: int, nivec: np.ndarray) -> float:
    """log F_i(n_i), the station-i factor of the product form at the per-class counts nivec."""
    from ...pfqn.ncld import pfqn_ncld
    nivec = np.asarray(nivec, dtype=float).reshape(1, -1)
    return float(pfqn_ncld(ctx.ST[i:i + 1, :] * ctx.V[i:i + 1, :], nivec,
                           np.zeros_like(nivec), ctx.mu[i:i + 1, :], dict(_NCLD_EXACT)).lG)


def _exact_log_prob_aggr(sn: NetworkStruct, i: int, nir: np.ndarray) -> float:
    """
    log Pr[n_i] = log F_i(n_i) + log G_{-i}(N - n_i) - log G(N) for a closed model:
    solver_nc_margaggr.m evaluated with SolverNC's 'exact' options, which is
    what getProbAggr.m calls under method 'exact'. The constants are taken by
    the exact recursion, not pfqn_ncld's default, which carries a relative
    error of order 1e-9 on these lattices.
    """
    from ...pfqn.ncld import pfqn_ncld
    from ..nc.prob import _margaggr_context
    ctx = _margaggr_context(sn, 0.0)  # lG supplied so the default solve is skipped
    nir = np.asarray(nir, dtype=float).reshape(-1)
    if np.any(nir < 0):
        return float('nan')
    Nminus = ctx.Nchain - nir @ ctx.chains
    if np.any(Nminus < 0):
        return float('-inf')
    C = ctx.Nchain.size
    if ctx.Lchain.shape[0] > 1:
        lG_minus_i = float(pfqn_ncld(np.delete(ctx.Lchain, i, axis=0), Nminus.reshape(1, -1),
                                     np.zeros((1, C)), np.delete(ctx.mu, i, axis=0),
                                     dict(_NCLD_EXACT)).lG)
    else:
        lG_minus_i = 0.0
    return _exact_log_F(ctx, i, nir) + lG_minus_i - _exact_lG(ctx)


def _exact_log_prob_sys_aggr(sn: NetworkStruct, state_matrix: np.ndarray) -> float:
    """
    log Pr[n] = sum_i log F_i(n_i) - log G(N) for a closed model, as
    solver_nc_jointaggr.m evaluates it under method 'exact' (stations holding
    no job contribute F_i = 1).
    """
    from ..nc.prob import _margaggr_context
    ctx = _margaggr_context(sn, 0.0)  # lG supplied so the default solve is skipped
    lPr = 0.0
    for i in range(state_matrix.shape[0]):
        nivec = np.asarray(state_matrix[i, :], dtype=float).reshape(-1)
        if np.any(nivec @ ctx.chains > 0):
            lPr += _exact_log_F(ctx, i, nivec)
    return lPr - _exact_lG(ctx)


def get_prob_norm_const_aggr(
    sn: NetworkStruct,
    result: SolverResults,
    options: Optional[Dict] = None,
) -> float:
    """
    Compute log normalizing constant for closed queueing network.

    For a closed network with population N = [N_1, ..., N_K], the normalizing
    constant is G = ∑_state P(state), where P is computed via MVA.

    Algorithm:
        1. If available from solver, use precomputed lG from MVA result
        2. Otherwise, compute via exact method using MVA
        3. Cache for future use

    Args:
        sn: Network structure
        result: Solver results
        options: Optional computation options

    Returns:
        log_G: Natural logarithm of normalizing constant

    Notes:
        - For open networks, returns 0.0 (G = ∞, log(G) is undefined)
        - Uses exact computation via MVA for closed networks
        - Caches result for efficiency

    References:
        MATLAB: matlab/src/solvers/MVA/@SolverMVA/getProbNormConstAggr.m
        - Reiser & Lavenberg (1980): Mean-Value Analysis
    """
    # Check if we have a precomputed value from solver
    if result.prob is not None and not np.isnan(result.prob.logNormConstAggr):
        return result.prob.logNormConstAggr

    # Check if network is open or closed
    is_open = False
    if sn.njobs is not None:
        is_open = np.any(np.isinf(sn.njobs))

    # Initialize cache if needed
    if result.prob is None:
        result.prob = ProbabilityResults()

    if is_open:
        # Open network: G = ∞, log(G) is undefined (use 0 as placeholder)
        log_G = 0.0
    else:
        # Closed network: compute via exact MVA algorithm
        # pfqn_mva_multichain never existed, so this branch raised ImportError on every closed model.
        from ...pfqn.mva import pfqn_mva
        from ...sn import sn_get_demands_chain

        # Get chain-level demands
        chain_data = sn_get_demands_chain(sn)
        Lchain = np.array(chain_data.Lchain, dtype=float)
        Nchain = chain_data.Nchain.flatten().astype(int)
        Z_chain = np.zeros(sn.nchains)

        # Delay stations become think time and leave the queueing demands, so they are not counted twice
        if sn.sched:
            from ...sn import SchedStrategy
            for i in range(sn.nstations):
                if sn.sched.get(i) == SchedStrategy.INF:
                    for c in range(sn.nchains):
                        if Lchain.shape[0] > i and c < Lchain.shape[1]:
                            Z_chain[c] += Lchain[i, c]
                    if Lchain.shape[0] > i:
                        Lchain[i, :] = 0.0

        # Exact MVA; its last output is the log normalizing constant
        log_G = float(pfqn_mva(Lchain, Nchain, Z_chain)[-1])

    # Cache result
    result.prob.logNormConstAggr = log_G

    return log_G


# Helper methods for result caching

def _add_cache_methods_to_probability_results():
    """Add caching helper methods to ProbabilityResults."""
    def has_cached_aggr(self, ist, method):
        key = (ist, method)
        return key in getattr(self, '_aggr_cache', {})

    def get_cached_aggr(self, ist, method):
        key = (ist, method)
        return getattr(self, '_aggr_cache', {}).get(key, (np.nan, 0.0))

    def cache_aggr(self, ist, method, log_prob, prob):
        if not hasattr(self, '_aggr_cache'):
            self._aggr_cache = {}
        self._aggr_cache[(ist, method)] = (log_prob, prob)

    ProbabilityResults.has_cached_aggr = has_cached_aggr
    ProbabilityResults.get_cached_aggr = get_cached_aggr
    ProbabilityResults.cache_aggr = cache_aggr


# Initialize caching methods
_add_cache_methods_to_probability_results()


__all__ = [
    'get_prob_aggr',
    'get_prob_marg',
    'get_prob_sys_aggr',
    'get_prob_norm_const_aggr',
]

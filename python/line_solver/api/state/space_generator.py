"""
State space generation for LINE networks (pure Python).

This module generates the complete state space for queueing network analysis,
including all reachable and unreachable states.
"""

import numpy as np
from typing import Tuple, Optional, Dict, List
from .marginal import fromMarginal, toMarginal
from ...lang.base import NodeType

def spaceGenerator(sn, cutoff: Optional[np.ndarray] = None, options: dict = None) -> Tuple[np.ndarray, ...]:
    """
    Generate complete state space for queueing network analysis.

    Creates all possible network states including those not reachable from
    the initial state. For open classes, a cutoff parameter limits the
    maximum population to keep state space finite.

    Args:
        sn: NetworkStruct or Network object
        cutoff: Population cutoff limits for open classes
                Can be scalar (applies to all stations/classes) or matrix
        options: Optional configuration dictionary

    Returns:
        Tuple of:
        - SS: Complete state space matrix (rows = states, columns = state components)
        - SSh: Hashed state space for efficient lookups
        - sn: Updated network structure
        - Adj: Adjacency matrix for state transitions (SPN support)
        - ST: State transition information (SPN support)
    """
    # Handle Network object input
    if hasattr(sn, 'getStruct'):
        sn = sn.getStruct()

    if options is None:
        options = {}

    # Port of MATLAB State.spaceGenerator: build the per-node spaces
    # (spaceGeneratorNodes), cut the open classes off at the node capacities,
    # then compose the global space by chain-station positions. The pieces are
    # the ones ctmc_ssg uses (api/state/ctmc_ssg.py). This function used to take
    # the whole population vector as every station's marginal, so a model with
    # more than one station had no valid global state.
    from line_solver import _timeutil
    from .ctmc_ssg import _space_generator_nodes, _build_global_states

    R = sn.nclasses
    M = sn.nstations
    Np = np.asarray(sn.njobs, dtype=float).ravel().copy()
    is_open_class = np.isinf(Np)
    if np.any(is_open_class) and cutoff is None:
        raise ValueError('Unspecified cutoff for open classes in state space generator.')
    if cutoff is None:
        cutoff_matrix = np.zeros((M, R))  # closed model: the populations bound the space
    elif np.isscalar(cutoff):
        cutoff_matrix = np.full((M, R), cutoff, dtype=float)
    else:
        cutoff_matrix = np.atleast_2d(np.asarray(cutoff, dtype=float))

    with _timeutil.arm(_timeutil.budget_of(options)):
        capacityc = _space_generator_nodes(sn, cutoff_matrix, options)
        for r in range(R):
            if is_open_class[r]:
                # if replaced by sum, a station marginal could exceed its capacity
                Np[r] = np.max(capacityc[:, r])
        maxstates = options.get('ctmc_max_states', 3e6) if isinstance(options, dict) \
            else getattr(options, 'ctmc_max_states', 3e6)
        if maxstates is None or maxstates <= 0:
            maxstates = float('inf')
        SS, SSh = _build_global_states(sn, Np, is_open_class, capacityc,
                                       options=options, max_states=maxstates)

    # Draft SPN support, empty as in MATLAB
    Adj = np.array([])
    ST = np.array([])
    return SS, SSh, sn, Adj, ST


def space_closed_single(M: int, N: int) -> np.ndarray:
    """
    Twin of MATLAB State.spaceClosedSingle: the ways to place N jobs over M
    slots, one row each, in the row order of multichoose (first coordinate
    ascending).

    This is the lattice primitive the CTMC state space is built from, and the
    same one the MAM background chain enumerates a block with, so callers that
    need a closed population lattice must come here rather than roll their own
    composition recursion.

    Args:
        M: number of slots (stations or phases)
        N: number of jobs to place

    Returns:
        (C x M) integer array, C = nchoosek(N+M-1, M-1); no rows when M == 0
    """
    from ..pfqn import multichoose
    if M == 0:
        return np.zeros((0, 0), dtype=int)
    return np.atleast_2d(np.asarray(multichoose(int(M), int(N)), dtype=int))

def enumerate_all_populations(N: np.ndarray) -> np.ndarray:
    """
    Enumerate all population vectors n where 0 <= n[r] <= N[r].

    Uses JIT acceleration for large population spaces.

    Args:
        N: Maximum population per class

    Returns:
        Array of shape (total, n_classes) with all population vectors
    """
    N = np.asarray(N, dtype=np.int64).ravel()
    n_classes = len(N)
    total = int(np.prod(N + 1))

    # Pure Python fallback
    output = np.zeros((total, n_classes), dtype=np.int64)
    n = np.zeros(n_classes, dtype=np.int64)
    for row in range(total):
        output[row, :] = n
        pos = n_classes - 1
        while pos >= 0:
            n[pos] += 1
            if n[pos] <= N[pos]:
                break
            n[pos] = 0
            pos -= 1
    return output

def count_phase_distributions(n_jobs: int, n_phases: int) -> int:
    """
    Count the number of ways to distribute n_jobs across n_phases.

    Uses JIT acceleration when available.

    Args:
        n_jobs: Number of jobs to distribute
        n_phases: Number of phases

    Returns:
        Number of distinct distributions
    """
    # Pure Python fallback
    from scipy.special import comb
    if n_jobs == 0 or n_phases == 1:
        return 1
    return int(comb(n_jobs + n_phases - 1, n_phases - 1, exact=True))

def generate_phase_distributions(n_jobs: int, n_phases: int) -> np.ndarray:
    """
    Generate all ways to distribute n_jobs across n_phases.

    Uses JIT acceleration for large distributions.

    Args:
        n_jobs: Number of jobs to distribute
        n_phases: Number of phases

    Returns:
        Array of shape (count, n_phases) with all distributions
    """
    count = count_phase_distributions(n_jobs, n_phases)

    # Pure Python fallback
    output = np.zeros((count, n_phases), dtype=np.int64)
    if n_jobs == 0:
        return output
    if n_phases == 1:
        output[0, 0] = n_jobs
        return output

    state = np.zeros(n_phases, dtype=np.int64)
    state[0] = n_jobs
    row = 0
    while True:
        output[row, :] = state
        row += 1
        pos = n_phases - 2
        while pos >= 0 and state[pos] == 0:
            pos -= 1
        if pos < 0:
            break
        state[pos] -= 1
        state[pos + 1] += 1
        total_right = np.sum(state[pos + 2:])
        state[pos + 2:] = 0
        state[pos + 1] += total_right

    return output[:row]

def generate_integer_partitions(total: int, num_parts: int,
                                 max_vals: np.ndarray) -> np.ndarray:
    """
    Generate all constrained integer partitions.

    Generates all ways to partition total into num_parts where part[i] <= max_vals[i].
    Uses JIT acceleration for large partition spaces.

    Args:
        total: Total to partition
        num_parts: Number of parts
        max_vals: Maximum value for each part

    Returns:
        Array of shape (count, num_parts) with all partitions
    """
    max_vals = np.asarray(max_vals, dtype=np.int64).ravel()

    # Pure Python fallback using recursive generation
    results = []

    def _generate(pos, remaining, state):
        if pos == num_parts - 1:
            if remaining <= max_vals[pos]:
                state[pos] = remaining
                results.append(state.copy())
            return
        for v in range(min(remaining, int(max_vals[pos])) + 1):
            state[pos] = v
            _generate(pos + 1, remaining - v, state)

    _generate(0, total, np.zeros(num_parts, dtype=np.int64))

    if len(results) == 0:
        return np.zeros((0, num_parts), dtype=np.int64)
    return np.array(results, dtype=np.int64)

def find_state_in_space(state_space: np.ndarray, target: np.ndarray) -> int:
    """
    Search for a target state in a state space matrix.

    Uses JIT acceleration for large state spaces.

    Args:
        state_space: State space matrix (n_states x n_cols)
        target: Target state to find

    Returns:
        Index if found (0-based), -1 if not found
    """
    state_space = np.asarray(state_space)
    target = np.asarray(target)

    if state_space.ndim != 2 or len(state_space) == 0:
        return -1

    n_states, n_cols = state_space.shape

    # Pure Python fallback
    for i in range(n_states):
        if np.array_equal(state_space[i, :n_cols], target[:n_cols]):
            return i
    return -1

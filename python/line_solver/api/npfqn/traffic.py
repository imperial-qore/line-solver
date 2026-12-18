"""
NPFQN Traffic Merging and Splitting Algorithms.

Implements traffic flow operations for non-product-form queueing networks
including merging, splitting, and class switching capabilities.

Key functions:
    npfqn_traffic_merge: Merge multiple MMAP traffic flows
    npfqn_traffic_merge_cs: Merge with class switching
    npfqn_traffic_split_cs: Split traffic with class switching

References:
    Casale, G., et al. "LINE: A unified library for queueing network modeling."
"""

import numpy as np
from typing import Dict, List, Optional, Tuple, Union
import warnings

from ..mam import (
    mmap_normalize,
    mmap_super_safe,
    mmap_mark,
    mmap_compress,
    map_isfeasible,
)
from line_solver.api.io.errors import LineInputError


# Type alias for MMAP: List of numpy arrays [D0, D1, D2, ...]
MMAP = List[np.ndarray]


def _is_mmap_empty(mmap: Optional[MMAP]) -> bool:
    """Check if an MMAP is empty or None."""
    if mmap is None:
        return True
    if len(mmap) == 0:
        return True
    if mmap[0] is None or mmap[0].size == 0:
        return True
    return False


def _mmap_to_tuple(mmap: MMAP) -> Tuple[np.ndarray, List[np.ndarray]]:
    """Convert MMAP list representation to (D0, D_list) tuple."""
    D0 = mmap[0]
    D_list = mmap[1:] if len(mmap) > 1 else []
    return D0, D_list


def _tuple_to_mmap(D0: np.ndarray, D_list: List[np.ndarray]) -> MMAP:
    """Convert (D0, D_list) tuple to MMAP list representation."""
    return [D0] + D_list


def npfqn_traffic_merge(
    MMAPa: Dict[int, Optional[MMAP]],
    config_merge: str = "default",
    config_compress: Optional[str] = "default"
) -> Optional[MMAP]:
    """
    Merge multiple MMAP traffic flows.

    Port of matlab/src/api/npfqn/npfqn_traffic_merge.m: the non-empty flows are
    superposed pairwise with mmap_super(...,'match') (optionally followed by a
    mixture fit or replaced by the M3PP(2,m) interposition), compressed when
    asked, and normalised.

    Args:
        MMAPa: Dictionary of MMAP traffic flows to be merged.
               Keys are integer indices, values are MMAP lists [D0, D1, ...].
        config_merge: Merge configuration. Options:
            - "default", "super": pairwise mmap_super(..., 'match')
            - "mixture": after each superposition, if the MMAP is feasible,
              refit it with mmap_mixture_fit_mmap
            - "interpos": fit each flow with m3pp2m_fitc_theoretical and
              interleave the fits (m3pp2m_interleave)
        config_compress: Compression configuration. Options:
            - "default" (also when missing, i.e. None, as MATLAB, the JAR and
              C++ default a missing config.compress): mmap_compress(SMMAP)
            - "none": No compression
            Any other value compresses nothing, as MATLAB's switch, which acts
            on 'none' and 'default' only.

    Returns:
        Merged and normalized MMAP (a single flow is returned unchanged, as in
        MATLAB), or a zero MMAP if the input is empty.

    Raises:
        RuntimeError: If unsupported merge configuration is provided.

    Example:
        >>> mmap1 = [np.array([[-1.0]]), np.array([[1.0]])]
        >>> mmap2 = [np.array([[-2.0]]), np.array([[2.0]])]
        >>> result = npfqn_traffic_merge({0: mmap1, 1: mmap2})
    """
    from ..mam import mmap_super, mmap_isfeasible
    from ..mam.mmap_ops import mmap_mixture_fit_mmap

    # Filter out empty/None MMAPs
    valid_mmaps = []
    for key in sorted(MMAPa.keys()):
        mmap = MMAPa[key]
        if not _is_mmap_empty(mmap):
            valid_mmaps.append([np.asarray(D, dtype=np.float64) for D in mmap])

    n = len(valid_mmaps)

    if n == 0:
        # Return empty/default MMAP
        D0 = np.array([[0.0]])
        D_list = [np.array([[0.0]])]
        D0_norm, D_list_norm = mmap_normalize(D0, D_list)
        return _tuple_to_mmap(D0_norm, D_list_norm)

    if n == 1:
        # MATLAB: SMMAP = MMAP{1}; return (no normalization)
        return valid_mmaps[0]

    if config_merge in ["default", "super"]:
        SMMAP = valid_mmaps[0]
        for j in range(1, n):
            SMMAP = mmap_super(SMMAP, valid_mmaps[j], "match")

    elif config_merge == "mixture":
        SMMAP = valid_mmaps[0]
        for j in range(1, n):
            SMMAP = mmap_super(SMMAP, valid_mmaps[j], "match")
            if mmap_isfeasible(SMMAP):
                SMMAP = mmap_mixture_fit_mmap(SMMAP)

    elif config_merge == "interpos":
        # Interposition (MATLAB npfqn_traffic_merge.m): fit each flow to a
        # M3PP(2,m) matching its exact per-class count-variance deltas, then
        # interleave the fitted processes.
        from ...lib.m3a import m3pp2m_fitc_theoretical, m3pp2m_interleave
        FLOW = []
        for mm in valid_mmaps:
            FLOW.append(m3pp2m_fitc_theoretical(mm, 'exact_delta', 1.0, 1e6))
        SMMAP = m3pp2m_interleave(FLOW)
        # the interleave concatenates the class lists of its flows, while mark k
        # of every flow is class k: fold like marks together, as 'match' does
        R = len(FLOW[0]) - 2
        if any(len(f) - 2 != R for f in FLOW):
            raise LineInputError("Merged flows carry different numbers of classes.",
                                 error_id='LINE:input:Model')
        SMMAP = list(SMMAP[:2]) + [sum(SMMAP[2 + j * R + k] for j in range(len(FLOW)))
                                   for k in range(R)]

    else:
        raise LineInputError(f"Unsupported configuration for merge: {config_merge}", error_id='LINE:input:Option')

    # Apply compression if requested; a missing value is 'default', as in npfqn_traffic_merge.m
    if config_compress is None:
        config_compress = "default"
    if config_compress == "default":
        D0_c, D_list_c = mmap_compress(SMMAP[0], SMMAP[1:])
        SMMAP = _tuple_to_mmap(D0_c, D_list_c)

    # Normalize result
    D0_norm, D_list_norm = mmap_normalize(SMMAP[0], SMMAP[1:])

    return _tuple_to_mmap(D0_norm, D_list_norm)


def npfqn_traffic_split_cs(
    MMAP_input: MMAP,
    P: np.ndarray
) -> Dict[int, Optional[MMAP]]:
    """
    Split MMAP traffic flows with class switching.

    Decomposes a single MMAP into multiple MMAPs based on routing
    probabilities and class switching matrix.

    Args:
        MMAP_input: Input MMAP as list [D0, D1, D2, ...].
        P: Class switching probability matrix (R x J) where:

           - R is the number of arrival classes
           - J = M * R where M is the number of destinations
           - P[r, (jst-1)*R + s] = probability that class r arrival
             becomes class s at destination jst

    Returns:
        Dictionary mapping destination index to split MMAP.
        Keys are 0-indexed destination indices.

    Algorithm:
        1. Parse dimensions from P matrix
        2. For each destination, create MMAP with weighted marking matrices
        3. Normalize each result

    Example:
        >>> mmap = [np.array([[-3.0]]), np.array([[1.0]]), np.array([[2.0]])]
        >>> P = np.array([[0.8, 0.2, 0.5, 0.5], [0.3, 0.7, 0.6, 0.4]])
        >>> result = npfqn_traffic_split_cs(mmap, P)
    """
    P = np.asarray(P, dtype=np.float64)
    R = P.shape[0]  # Number of classes
    J = P.shape[1]  # Total columns = M * R
    M = int(np.round(J / R))  # Number of destinations

    D0 = np.asarray(MMAP_input[0], dtype=np.float64)
    n = D0.shape[0]  # State space size

    # Per-class arrival matrices live at M3A indices 2..R+1 (index 1 is the
    # aggregate D1), mirroring MATLAB MMAP{2+r}
    D_arrivals = []
    for r in range(R):
        if r + 2 < len(MMAP_input):
            D_arrivals.append(np.asarray(MMAP_input[r + 2], dtype=np.float64))
        else:
            D_arrivals.append(np.zeros((n, n)))

    # Also need D1 (total arrivals) from original MMAP
    if len(MMAP_input) > 1:
        D1_total = np.asarray(MMAP_input[1], dtype=np.float64).copy()
    else:
        D1_total = np.zeros((n, n))

    SMMAP: Dict[int, Optional[MMAP]] = {}

    for jst in range(M):
        # Initialize split MMAP for this destination
        # D0_split = D0 + D1 (hidden + arrivals become hidden)
        D0_split = D0.copy() + D1_total.copy()
        D1_split = np.zeros((n, n))

        # Marking matrices for each class at this destination
        D_list_split = []
        for s in range(R):
            D_s = np.zeros((n, n))
            for r in range(R):
                # Weight by class switching probability
                # P[r, jst * R + s] = prob class r becomes class s at dest jst
                if jst * R + s < J:
                    weight = P[r, jst * R + s]
                else:
                    weight = 0.0
                D_s = D_s + weight * D_arrivals[r]

            D_list_split.append(D_s)
            D1_split = D1_split + D_s
            # the split flow moves OUT of the hidden part D0 (initialized to
            # D0 + D1 with all arrivals folded in), mirroring MATLAB
            # npfqn_traffic_split_cs
            D0_split = D0_split - D_s

        # Normalize. mmap_normalize consumes the full tail [D1, Dc1..DcR] with
        # the aggregate first, so the aggregate must lead the per-class list;
        # passing the per-class matrices alone would make it read Dc1 as the
        # aggregate and drop DcR, zeroing a single-class flow outright.
        # Mirrors MATLAB npfqn_traffic_split_cs, which normalizes the whole
        # {D0, D1, Dc1..DcR} cell.
        D0_norm, D_list_norm = mmap_normalize(D0_split, [D1_split] + D_list_split)
        SMMAP[jst] = _tuple_to_mmap(D0_norm, D_list_norm)

    return SMMAP


def npfqn_traffic_merge_cs(
    MMAPs: Dict[int, MMAP],
    prob: np.ndarray,
    config: str = "default"
) -> Optional[MMAP]:
    """
    Merge MMAP traffic flows with class switching.

    Combines multiple MMAPs while applying class switching transformations
    based on the probability matrix.

    Args:
        MMAPs: Dictionary of MMAP traffic flows indexed by source.
        prob: Class switching probability matrix ((n*R) x R) where:

              - n is the number of sources
              - R is the number of classes
              - prob[(i-1)*R + r, s] = probability that class r from source i
                becomes class s in the merged stream
        config: Merge configuration ("default" or "super").

    Returns:
        Merged MMAP with class switching applied, or None if empty.

    Algorithm:
        1. Apply mmap_mark to each source MMAP to encode class switching
        2. Superpose all marked MMAPs
        3. Return result

    Example:
        >>> mmap1 = [np.array([[-1.0]]), np.array([[0.5]]), np.array([[0.5]])]
        >>> mmap2 = [np.array([[-2.0]]), np.array([[1.0]]), np.array([[1.0]])]
        >>> prob = np.array([[0.8, 0.2], [0.3, 0.7], [0.6, 0.4], [0.5, 0.5]])
        >>> result = npfqn_traffic_merge_cs({0: mmap1, 1: mmap2}, prob)
    """
    prob = np.asarray(prob, dtype=np.float64)
    n = len(MMAPs)
    R = prob.shape[1]  # Number of output classes

    if n == 0:
        return None

    # Create copies and apply class switching via mmap_mark
    MMAP_marked: Dict[int, Tuple[np.ndarray, List[np.ndarray]]] = {}

    for i, key in enumerate(sorted(MMAPs.keys())):
        mmap = MMAPs[key]
        D0, D_list = _mmap_to_tuple(mmap)

        # Build class switching matrix P for this source
        P_local = np.zeros((R, R))
        for r in range(R):
            for s in range(R):
                idx = i * R + r
                if idx < prob.shape[0]:
                    P_local[r, s] = prob[idx, s]

        # Apply marking with class switching
        D0_marked, D_list_marked = mmap_mark(D0, D_list, P_local)
        MMAP_marked[i] = (D0_marked, D_list_marked)

    # Handle single source case
    if n == 1:
        D0, D_list = list(MMAP_marked.values())[0]
        return _tuple_to_mmap(D0, D_list)

    # Merge using superposition
    if config in ["default", "super"]:
        mmap_tuples = list(MMAP_marked.values())
        D0_result, D_list_result = mmap_super_safe(mmap_tuples, method="match")
        return _tuple_to_mmap(D0_result, D_list_result)

    return None


__all__ = [
    'npfqn_traffic_merge',
    'npfqn_traffic_split_cs',
    'npfqn_traffic_merge_cs',
]

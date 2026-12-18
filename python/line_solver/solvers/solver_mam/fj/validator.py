"""
Fork-Join topology validator.

Validates that a network conforms to the homogeneous Fork-Join structure that
FJ_codes solves (matlab/src/api/fj/fj_is_homogeneous.m).
"""

import numpy as np
from typing import Tuple, Optional
from dataclasses import dataclass

from ....api.sn.network_struct import NetworkStruct, NodeType


@dataclass
class FJValidationResult:
    """Result of Fork-Join topology validation."""
    is_fj: bool
    reason: Optional[str]
    K: Optional[int] = None  # Number of parallel queues
    fork_idx: Optional[int] = None  # Fork node index
    join_idx: Optional[int] = None  # Join node index
    queue_indices: Optional[list] = None  # station indices of the parallel queues


def fj_is_homogeneous(sn: NetworkStruct) -> FJValidationResult:
    """
    Check for a single fork-join pair with homogeneous parallel branches.

    This is NOT a test for the presence of Fork/Join nodes (use sn_has_fork_join
    for that): most fork-join models fail this predicate. It is the reference
    predicate, matlab/src/api/fj/fj_is_homogeneous.m, as ported in
    line_solver.lib.thirdparty.fj.fj_is_homogeneous: an open model with one
    paired Fork/Join, no join quorum, K Queue nodes routed Fork -> Queue -> Join
    with identical service processes for every class, FCFS or PS.

    Args:
        sn: Compiled NetworkStruct

    Returns:
        FJValidationResult with validation status and details; queue_indices
        holds the STATION indices of the parallel queues
    """
    from line_solver.lib.thirdparty.fj import fj_is_homogeneous as _fj_is_homogeneous
    is_fj, info = _fj_is_homogeneous(sn)
    if not is_fj:
        return FJValidationResult(False, info.errorMsg)
    n2s = np.ravel(np.asarray(sn.nodeToStation)).astype(int)
    return FJValidationResult(
        is_fj=True,
        reason=None,
        K=info.K,
        fork_idx=info.forkIdx,
        join_idx=info.joinIdx,
        queue_indices=[int(n2s[i]) for i in info.queueIdx]
    )


def classify_distribution(scv: float, rate: float) -> str:
    """
    Classify service distribution based on SCV.

    Args:
        scv: Squared coefficient of variation
        rate: Service rate (not used for classification, but available)

    Returns:
        Distribution type: 'M' (Exponential), 'E' (Erlang), 'H' (Hyperexp), 'G' (General)
    """
    if scv < 0.01:
        return 'D'  # Deterministic
    elif np.isclose(scv, 1.0, rtol=0.1):
        return 'M'  # Exponential (Markovian)
    elif scv < 1.0:
        return 'E'  # Erlang-like (SCV < 1)
    elif scv > 1.0:
        return 'H'  # Hyperexponential-like (SCV > 1)
    else:
        return 'G'  # General

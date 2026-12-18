"""
Decomposition with MMAP arrivals (dec.source) algorithm.

This is the default MAM algorithm that decomposes a queueing network into
individual stations and solves each station with an MMAP arrival process.

Algorithm:
1. Build MMAP arrival process for each station based on routing
2. Iterate: adjust lambda → solve queues → check convergence
3. For each queue, compute metrics (QN, UN, RN) using queue analysis
4. Update arrival rates based on queue utilizations

References:
    MATLAB: matlab/src/solvers/MAM/solver_mam_basic.m (370 lines)
    MATLAB: matlab/src/solvers/MAM/solver_mam_basic.m
"""

import numpy as np
import time
from typing import Dict, Tuple, Optional
from dataclasses import dataclass

from . import MAMAlgorithm, MAMResult
from ..utils.network_adapter import (
    extract_mam_params,
    extract_visit_counts,
    check_closed_network,
    check_product_form,
)
from ....api.solvers.mam.handler import (
    solver_mam_basic as handler_solver_mam_basic,
    SolverMAMOptions as HandlerOptions,
)


@dataclass
class DecSourceOptions:
    """Options for dec.source solver."""
    tol: float = 1e-6
    max_iter: int = 100
    space_max: int = 1000
    verbose: bool = False


class DecSourceAlgorithm(MAMAlgorithm):
    """Decomposition with MMAP arrivals (default method)."""

    @staticmethod
    def supports_network(sn) -> Tuple[bool, Optional[str]]:
        """Check if network can be solved by dec.source.

        dec.source supports:
        - Open and closed networks
        - Single and multiple classes
        - FCFS, LCFS, PS, and priority scheduling
        - General phase-type service distributions

        Args:
            sn: NetworkStruct

        Returns:
            (can_solve, reason_if_not)
        """
        # see _kb/06-solver-catalog.md (MAM: "dec.mmap/dec.source on Fork-Join")
        return True, None

    def solve(self, sn, options=None) -> MAMResult:
        """Solve the network using decomposition with MMAP arrivals.

        Uses the handler implementation that matches MATLAB solver_mam_basic.m

        Args:
            sn: NetworkStruct from Network.compileStruct()
            options: DecSourceOptions or SolverMAMOptions (optional)

        Returns:
            MAMResult with QN, UN, RN, TN metrics
        """
        start_time = time.time()

        # Convert options to handler options
        handler_opts = HandlerOptions()
        if options is not None:
            if hasattr(options, 'tol'):
                handler_opts.tol = options.tol
            if hasattr(options, 'max_iter'):
                handler_opts.iter_max = options.max_iter
            if hasattr(options, 'verbose'):
                handler_opts.verbose = options.verbose
            if hasattr(options, 'space_max'):
                handler_opts.space_max = options.space_max

        # Call the handler implementation (matches MATLAB solver_mam_basic.m)
        handler_result = handler_solver_mam_basic(sn, handler_opts)

        runtime = time.time() - start_time

        # Convert handler result to MAMResult
        # TN must be station-level (M x K) for getAvgNode and getAvg compatibility
        TN = handler_result.T if handler_result.T is not None else np.zeros_like(handler_result.Q)

        return MAMResult(
            QN=handler_result.Q,
            UN=handler_result.U,
            RN=handler_result.R,
            TN=TN,
            CN=handler_result.C,
            XN=handler_result.X,
            totiter=handler_result.it,
            method="dec.source",
            runtime=runtime
        )


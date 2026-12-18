"""
Fork-Join solver integration for SolverMAM.

Detects Fork-Join topologies and applies specialized analysis using
FJ_codes for accurate percentile response time computation.
"""

import numpy as np
import time
from typing import Optional, List, Tuple

from ....api.sn.network_struct import NetworkStruct
from .validator import fj_is_homogeneous
from .extractor import fj_extract_params


class FJSolver:
    """Specialized solver for Fork-Join networks."""

    def __init__(self, verbose: bool = False):
        """Initialize FJ solver."""
        # A diagnostic trace, so only at DEBUG: the analyzer hands over options.verbose, whose STD default is truthy and
        # used to print these lines on every fork-join solve.
        v = getattr(verbose, 'value', verbose)
        self.verbose = not isinstance(v, bool) and isinstance(v, (int, float)) and v >= 2

    def can_solve(self, sn: NetworkStruct) -> Tuple[bool, Optional[str]]:
        """
        Check if network has valid Fork-Join topology.

        Args:
            sn: NetworkStruct to analyze

        Returns:
            (can_solve, reason_if_not)
        """
        result = fj_is_homogeneous(sn)
        return result.is_fj, result.reason

    def compute_percentiles(self, sn: NetworkStruct, percentiles: List[float],
                          mean_response_time: float):
        """
        Compute response time percentiles for Fork-Join network.

        Args:
            sn: NetworkStruct (must be valid Fork-Join)
            percentiles: List of percentiles to compute (0-100)
            mean_response_time: Mean response time (optional, for validation)

        Returns:
            FJPercentileResult with percentile response times, or None if not FJ
        """
        from line_solver.lib.thirdparty.fj.fj_codes import (
            fj_percentiles_fork_join,
            fj_percentiles_general,
            FJPercentileResult,
        )
        # Validate topology
        result = fj_is_homogeneous(sn)
        if not result.is_fj:
            return None


        # Extract parameters
        params = fj_extract_params(sn)
        if params is None:
            return None

        K = params.K
        lambda_total = params.lambda_total
        service_rates = params.service_rates
        service_scv = params.service_scv

        if self.verbose:
            print(f"FJ Solver: K={K} parallel queues")
            print(f"  λ_total={lambda_total:.4f}")
            print(f"  Service rates: {service_rates[:, 0] if service_rates.ndim > 1 else service_rates}")
            print(f"  Service SCV: {service_scv[:, 0] if service_scv.ndim > 1 else service_scv}")

        # Check if all queues are exponential (M/M/c case)
        is_exponential = True
        if service_scv.size > 0:
            scv_vals = service_scv.flatten()
            for scv in scv_vals:
                if not np.isclose(scv, 1.0, rtol=0.1):
                    is_exponential = False
                    break

        # Compute percentiles
        if is_exponential:
            # see _kb/06-solver-catalog.md (MAM: "Marked (MMAP) source
            # construction" area) for the returnRT2/mainFJ K=1/K=2/interp rationale
            from line_solver.lib.thirdparty.fj.return_rt2 import return_rt2
            mu = float(service_rates[0, 0] if service_rates.ndim > 1 else service_rates[0])
            lam = float(lambda_total)
            pers01 = np.clip(np.asarray(percentiles, dtype=float) / 100.0, 1e-6, 1.0 - 1e-9)
            # Adaptive QBD truncation from utilization (matches the JAR).
            rho = lam / mu if mu > 0 else 0.0
            if 0.0 < rho < 1.0:
                tail = max(1e-6, (1.0 - float(np.max(pers01))) / 10.0)
                Cq = int(np.ceil(np.log(tail) / np.log(rho)))
                Cq = max(20, min(100, Cq))
            else:
                Cq = 100
            rt2 = return_rt2([[-lam]], [[lam]], [1.0], [[-mu]], [mu], pers01, Cq)[:, 1]
            # RT1: exact M/M/1 sojourn percentile (exponential, rate mu-lambda).
            rate1 = mu - lam
            if rate1 > 0:
                rt1 = np.array([-np.log(1.0 - p) / rate1 for p in pers01])
            else:
                rt1 = rt2
            if K == 1:
                rtp = rt1
            elif K == 2:
                rtp = rt2
            else:
                rtp = rt1 + (rt2 - rt1) * (np.log(K) / np.log(2.0))
            fj_result = FJPercentileResult(
                percentiles=list(percentiles),
                response_times=[float(v) for v in rtp],
                mean_response_time=float(mean_response_time),
                K=K,
            )
        else:
            # Use general distribution analysis
            fj_result = fj_percentiles_general(K, lambda_total, service_rates, service_scv, percentiles)

        return fj_result

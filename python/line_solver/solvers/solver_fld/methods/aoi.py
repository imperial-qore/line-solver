"""
Age of Information (AoI) analysis method for SolverFLD.

Integrates aoi-fluid solvers into the FLD solver framework for computing AoI
and PAoI distributions in single-queue systems.
"""

import time
from typing import Optional

import numpy as np

from ..options import SolverFLDOptions, FLDResult
from line_solver.api.sn import NetworkStruct
from line_solver.lib.thirdparty.aoi import (
    aoi_is_aoi,
    aoi_extract_params,
    solve_bufferless,
    solve_singlebuffer,
)


def _stationary(Q: np.ndarray) -> np.ndarray:
    """Stationary row vector of an irreducible generator Q."""
    A = Q.copy()
    A[:, 0] = 1.0
    b = np.zeros(Q.shape[0])
    b[0] = 1.0
    return np.linalg.solve(A.T, b)


def _aoi_queue_metrics(aoi_info: dict, aoi_params: dict) -> dict:
    """
    Exact metrics of the finite-capacity AoI queue from its explicit CTMC.

    Until 2026-11-14 these were the infinite-buffer M/M/1 rho/(1-rho), which
    gave QN = 1 at a capacity-1 station with UN = 0.5. X is the DELIVERED
    throughput and the caller reports RN = Q/X, the convention the fluid
    analyzer imposes on every branch (solver_fluid_analyzer.m). Under FCFS that
    is the sojourn of an accepted update; under preemption or replacement it is
    the queue time per DELIVERED update.
    """
    sigma = np.atleast_2d(np.asarray(aoi_params['sigma'], dtype=float)).reshape(1, -1)
    S = np.atleast_2d(np.asarray(aoi_params['S'], dtype=float))
    l = S.shape[0]
    nu = -S @ np.ones((l, 1))
    if aoi_info['systemType'] == 'bufferless':
        # PH/PH/1/1 with preemption p: idle arrival phases, then the busy
        # (arrival, service) pairs, arrival-major (Q11/Q33 of solveBufferless).
        tau = np.atleast_2d(np.asarray(aoi_params['tau'], dtype=float)).reshape(1, -1)
        T = np.atleast_2d(np.asarray(aoi_params['T'], dtype=float))
        p = float(aoi_params['p'])
        ka = T.shape[0]
        kappa = -T @ np.ones((ka, 1))
        Q00 = T
        Q01 = np.kron(kappa @ tau, sigma)
        Q10 = np.kron(np.eye(ka), nu)
        Q11 = (np.kron(T, np.eye(l)) + np.kron(np.eye(ka), S)
               + (1.0 - p) * np.kron(kappa @ tau, np.eye(l))
               + p * np.kron(kappa @ tau, np.ones((l, 1)) @ sigma))
        pi = _stationary(np.block([[Q00, Q01], [Q10, Q11]]))
        pbusy = pi[ka:]
        U = float(pbusy.sum())
        X = float(pbusy @ np.kron(np.ones((ka, 1)), nu).ravel())
        return {'U': U, 'Q': U, 'X': X}
    # Single-buffer M/PH/1/2 with replacement r: a replacement swaps the
    # waiting update for the fresh one and leaves the queue length unchanged.
    lam = float(aoi_params['lambda_rate'])
    Q = np.block([
        [np.array([[-lam]]), lam * sigma, np.zeros((1, l))],
        [nu, S - lam * np.eye(l), lam * np.eye(l)],
        [np.zeros((l, 1)), nu @ sigma, S],
    ])
    pi = _stationary(Q)
    p1 = float(pi[1:l + 1].sum())
    p2 = float(pi[l + 1:].sum())
    X = float((pi[1:l + 1] + pi[l + 1:]) @ nu.ravel())
    return {'U': p1 + p2, 'Q': p1 + 2.0 * p2, 'X': X}


class AoIMethod:
    """Age of Information solver method for single-queue systems."""

    def __init__(self, sn: NetworkStruct, options: Optional[SolverFLDOptions] = None):
        """
        Initialize AoI method.

        Parameters
        ----------
        sn : NetworkStruct
            Network structure
        options : SolverFLDOptions, optional
            Solver options (may contain aoi_preemption override)
        """
        self.sn = sn
        self.options = options or SolverFLDOptions()

    def solve(self) -> FLDResult:
        """
        Solve AoI analysis.

        Workflow:
        1. Validate network topology (aoi_is_aoi)
        2. Extract parameters (aoi_extract_params)
        3. Solve using appropriate solver (bufferless or singlebuffer)
        4. Compute standard FLD metrics (QN, UN, RN, TN)
        5. Package results in FLDResult

        Returns
        -------
        result : FLDResult
            Result container with:
            - Standard metrics: QN, UN, RN, TN
            - AoI-specific: aoiResults dict with AoI/PAoI parameters
        """
        start_time = time.time()

        try:
            # Step 1: Validate topology
            is_valid, aoi_info = aoi_is_aoi(self.sn)
            if not is_valid:
                raise ValueError(f"Invalid AoI topology: {aoi_info.get('reason', 'Unknown error')}")

            # Step 2: Extract parameters
            aoi_params, solver_config = aoi_extract_params(self.sn, aoi_info, self.options)

            # Step 3: Solve
            if aoi_info['systemType'] == 'bufferless':
                aoi_result = solve_bufferless(**aoi_params)
            else:
                aoi_result = solve_singlebuffer(**aoi_params)

            if aoi_result['status'] != 'success':
                raise RuntimeError(f"AoI solver failed: {aoi_result.get('error_message', 'Unknown')}")

            # Step 4: Compute standard FLD metrics
            source_station = int(aoi_info['sourceStation'])
            queue_station = int(aoi_info['queueStation'])
            class_idx = int(aoi_info['openClass'])
            m = int(self.sn.nstations)
            k = int(self.sn.nclasses)

            lambda_arr = self._get_rate(source_station, class_idx, fallback=0.5)
            metrics = _aoi_queue_metrics(aoi_info, aoi_params)

            QN = np.zeros((m, k))
            UN = np.zeros((m, k))
            RN = np.zeros((m, k))
            TN = np.zeros((m, k))
            CN = np.zeros((1, k))
            XN = np.zeros((1, k))

            UN[queue_station, class_idx] = metrics['U']
            TN[queue_station, class_idx] = metrics['X']
            if 0 <= source_station < m:
                TN[source_station, class_idx] = lambda_arr
            QN[queue_station, class_idx] = metrics['Q']
            RN[queue_station, class_idx] = metrics['Q'] / metrics['X']
            CN[0, class_idx] = RN[queue_station, class_idx]
            XN[0, class_idx] = lambda_arr  # TN at the reference station, as MATLAB

            # Step 5: Package results
            runtime = time.time() - start_time

            result = FLDResult(
                QN=QN,
                UN=UN,
                RN=RN,
                TN=TN,
                CN=CN,
                XN=XN,
                t=None,
                QNt={},
                UNt={},
                xvec=None,
                iterations=1,
                runtime=runtime,
                method='aoi',
                aoiResults=aoi_result,
                aoiConfig=solver_config,
            )

            return result

        except Exception as e:
            runtime = time.time() - start_time
            raise RuntimeError(f"AoI method failed after {runtime:.3f}s: {str(e)}") from e

    def _get_rate(self, station: int, class_idx: int, fallback: float) -> float:
        if hasattr(self.sn, 'rates') and self.sn.rates is not None:
            rates = np.asarray(self.sn.rates, dtype=float)
            if rates.ndim == 2 and station < rates.shape[0] and class_idx < rates.shape[1]:
                return float(rates[station, class_idx])
        if hasattr(self.sn, 'lambda_arr') and self.sn.lambda_arr is not None:
            lambda_arr = np.asarray(self.sn.lambda_arr, dtype=float).reshape(-1)
            if class_idx < len(lambda_arr):
                return float(lambda_arr[class_idx])
        return float(fallback)


def run_aoi_analysis(sn: NetworkStruct, options: Optional[SolverFLDOptions] = None) -> FLDResult:
    """
    Run AoI analysis on network.

    Convenience function that creates AoIMethod and solves.

    Parameters
    ----------
    sn : NetworkStruct
        Network structure
    options : SolverFLDOptions, optional
        Solver options

    Returns
    -------
    result : FLDResult
        Solution with AoI metrics attached
    """
    method = AoIMethod(sn, options)
    return method.solve()

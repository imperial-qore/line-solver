"""
MFQ Method: Markovian Fluid Queue Solver for Single-Queue Networks.

Analyzes a single-queue (Source -> Queue -> Sink) system. Exponential classes
use the M/M/c closed form, which is exact. A class with a multi-phase arrival
or service process is solved as a Markov-modulated FLUID queue (FluFluQueue,
c = 1 only): that is a fluid approximation of the discrete queue, not its exact
solution (H2/M/1 of gallery_hypm1 gives 7.16 against the exact 10.16). Use
SolverMAM for the exact PH/PH/1.

Overview
--------
The MFQ method specializes in single-queue analysis with:
- Markovian (exponential) arrivals and service
- Multiple exponential servers (M/M/c)
- Markovian Arrival Process (MAP) arrivals
- Phase-type (PH) service distributions
- Exact analytical solution for M/M/c
- Markov-modulated fluid queue for MAP/PH/1 (BUTools FluFluQueue, approximate)

Topology Restrictions
---------------------
MFQ requires single-queue topology:
    Source → Single Queue → Sink

Not suitable for:
- Tandem networks (multiple queues in series)
- Networks with splitting/merging
- Load-balancing configurations
- Fork-join patterns

Solution Method
---------------
For M/M/c queues (most common):
1. Extract arrival rate λ and service rate μ
2. Compute Erlang-C formula: Pw = probability of waiting
3. Apply steady-state equations
4. Compute queue length, response time, utilization

Formula for M/M/c:
    ρ = λ / (c × μ) = utilization per server
    Pw = (A^c / c!) / (A^c / c! + (1-ρ) Σ_{i=0}^{c-1} (A^i / i!))
    L = Lq + λ/μ  (queue length including in-service)
    W = Wq + 1/μ  (response time including service)

Where:
    A = λ / μ = traffic intensity
    Lq = Pw × ρ / (1 - ρ) = waiting queue length
    Wq = Lq / λ = waiting time

Stability Condition
------------------
System must be stable: ρ < 1
Equivalently: λ < c × μ
If violated, returns infinite queue length and response time

Performance
-----------
Fastest method due to analytical solution:
- Complexity: O(K) where K = number of classes
- Typical runtime: <0.001 seconds
- No ODE integration needed
- Exact for M/M/c (within numerical precision)

Advantages
----------
1. Exact analytical solution for M/M/c
2. Extremely fast execution
3. No tuning parameters (except global options)
4. Handles multi-server queues correctly
5. Works with multiple job classes

Disadvantages
-------------
1. Single-queue networks only (no multi-station analysis)
2. Limited to Markovian arrivals/service
3. Cannot analyze complex network topologies
4. No transient analysis (steady-state only)
5. No FCFS approximation or state-dependent rates

Usage Examples
--------------

Analyzing M/M/1 queue:
    >>> from line_solver.solvers import SolverFLD
    >>> solver = SolverFLD(network, method='mfq')
    >>> solver.runAnalyzer()
    >>> QN = solver.getAvgQLen()
    >>> RN = solver.getAvgRespT()

Analyzing M/M/c with multiple servers:
    >>> # Network with c=4 servers
    >>> solver = SolverFLD(network, method='mfq')
    >>> solver.runAnalyzer()
    >>> util = solver.getAvgUtil()  # Will be < 1 (distributed across servers)

Multi-class M/M/c:
    >>> # Network with 2 job classes
    >>> solver = SolverFLD(network, method='mfq')
    >>> solver.runAnalyzer()
    >>> QN = solver.result.QN  # Shape (1, 2)
    >>> # QN[0, 0] = class 0 queue length
    >>> # QN[0, 1] = class 1 queue length

Comparing with other methods:
    >>> mfq = SolverFLD(network, method='mfq').runAnalyzer()
    >>> matrix = SolverFLD(network, method='matrix').runAnalyzer()
    >>> print(f"MFQ Q: {mfq.result.QN}")
    >>> print(f"Matrix Q: {matrix.result.QN}")
    >>> # MFQ should be more accurate for single queue

Mathematical Details
---------------------
Erlang-C Formula:
The probability that a customer has to wait in an M/M/c queue is:

    Pw = (1/c) × (A^c / c!) × [c / (c - A)]
         ────────────────────────────────────
         (1/c) × (A^c / c!) × [c / (c - A)] + Σ_{i=0}^{c-1} (A^i / i!)

This is approximated by:
    Pw = (A^c / c!) / [A^c / c! + (1 - A/c) × Σ_{i=0}^{c-1} (A^i / i!)]

Queue Length (Lq - waiting queue only):
    Lq = Pw × ρ / (1 - ρ) = Pw × A / (c - A)

Total Queue Length (L - waiting + in-service):
    L = Lq + λ / μ = Lq + A

Response Time (W):
    W = Wq + 1/μ = (Lq/λ) + (1/μ) = L / λ

References
----------
- Erlang, A.K. (1917). "Solution of some problems in the theory of probabilities
  of significance in automatic telephone exchanges"
- BUTools: Matrix-analytic methods library
- Neuts, M.F. (1981). Matrix-Geometric Solutions in Stochastic Models

See Also
--------
- matrix: General ODE-based fluid method
- diffusion: Stochastic SDE method for closed networks
- closing: FCFS approximation with Coxian fitting
"""

import numpy as np
import time
import math
from typing import Optional, TYPE_CHECKING, Dict, Tuple

if TYPE_CHECKING:
    from ...api.sn import NetworkStruct

from ..options import SolverFLDOptions, FLDResult
from line_solver.api.io.errors import LineUnsupportedError, LineUnsupportedValueError


class MFQMethod:
    """MFQ method for fluid analysis of single-queue systems.

    Uses the Erlang-C closed form for exponential M/M/c classes and the
    BUTools Markov-modulated fluid queue (FluFluQueue) for MAP/PH/1 classes;
    the latter approximates the discrete queue (see the module docstring).

    Provides the fastest and most accurate solution for bottleneck
    queue analysis in larger networks by isolating and solving the critical
    resource independently.

    Attributes
    ----------
    sn : NetworkStruct
        Single-queue network structure
    options : SolverFLDOptions
        Configuration (most options ignored, method only needs basic setup)
    iterations : int
        Number of iterations (always 1 for MFQ - analytical solution)
    runtime : float
        Execution time in seconds (typically <0.001s)

    Examples
    --------
    Direct instantiation:
        >>> from line_solver.api.sn import NetworkStruct
        >>> sn = NetworkStruct()  # ... configure single-queue network ...
        >>> method = MFQMethod(sn, SolverFLDOptions())
        >>> result = method.solve()

    Via SolverFLD:
        >>> solver = SolverFLD(network, method='mfq')
        >>> solver.runAnalyzer()
        >>> qlen = solver.getAvgQLen()

    Notes
    -----
    - Provides exact M/M/c solution
    - Fastest method (no ODE integration)
    - Single-queue topology only (Source → Queue → Sink)
    - Multi-class support via per-class analysis
    - No tuning parameters
    """

    def __init__(self, sn, options: SolverFLDOptions):
        """Initialize MFQ method for single-queue analysis.

        Parameters
        ----------
        sn : NetworkStruct
            Compiled network structure. Must represent a single-queue topology:
            exactly one queue station (plus source/sink nodes).
        options : SolverFLDOptions
            Configuration object. Most options are unused (no ODE tuning needed).
            Only 'verbose' may be useful for debugging.

        Raises
        ------
        ValueError
            If network has more than one queue station.
            Message: "MFQ method requires single-queue topology"

        Examples
        --------
        >>> sn = create_mm1_network()  # Single-queue network
        >>> opts = SolverFLDOptions(verbose=True)
        >>> method = MFQMethod(sn, opts)  # Validates topology in __init__
        >>> result = method.solve()

        Invalid usage (will raise ValueError):
        >>> sn = create_tandem_network()  # 2 queues
        >>> method = MFQMethod(sn, opts)  # Raises: "MFQ method requires single-queue"
        """
        self.sn = sn
        self.options = options
        self.iterations = 0
        self.runtime = 0.0

        # Validate single-queue topology
        if not self._is_single_queue():
            raise LineUnsupportedValueError("MFQ method requires single-queue topology", error_id='LINE:unsupported:Structure')
    def _count_open_arriving_classes(self) -> int:
        """Classes with a positive arrival rate at the Source, read as solve() reads them."""
        lam = np.asarray(self._extract_queue_parameters()['lambda_arr'], dtype=float)
        return int(np.sum(np.isfinite(lam) & (lam > 0)))

    def _is_single_queue(self) -> bool:
        """Check if topology is single queue (Source → Queue → Sink).

        Returns:
            True if network has exactly one service queue (excluding Source/Sink)
        """
        if not hasattr(self.sn, 'nstations'):
            return False

        nodetype = getattr(self.sn, 'nodetype', None)
        if nodetype is None:
            return int(self.sn.nstations) == 1

        nodetype = np.asarray(nodetype).flatten()
        if nodetype.size == 0:
            return int(self.sn.nstations) == 1

        # see _kb/06-solver-catalog.md (Fluid: "Fallback/utility numeric
        # methods") for the mfq topology-detection fallback rationale
        if nodetype.size == int(self.sn.nstations):
            return int(self.sn.nstations) == 1

        # Count only Queue/Delay nodes, not Source/Sink nodes.
        service_stations = sum(1 for nt in nodetype if nt in [2, 3])
        if service_stations == 0:
            return int(self.sn.nstations) == 1

        return service_stations == 1

    def solve(self) -> FLDResult:
        """Solve single-queue system using analytical M/M/c formulas.

        Extracts queue parameters (arrival rate, service rate, number of servers),
        applies Erlang-C formula, and computes steady-state metrics.

        Returns
        -------
        FLDResult
            Result object containing:
            - QN[0, k] = queue length for class k
            - UN[0, k] = utilization for class k
            - RN[0, k] = response time for class k
            - TN[0, k] = throughput for class k
            - CN[0, k] = cycle time (same as RN for single queue)
            - XN[0, k] = system throughput (same as TN)
            - method = 'mfq'
            - iterations = 1
            - runtime = execution time in seconds

        Raises
        ------
        Exception
            If parameter extraction fails or analytical solution encounters error

        Notes
        -----
        For unstable systems (ρ ≥ 1):
        - QN returns np.inf
        - UN returns 1.0
        - RN returns np.inf
        - TN returns arrival rate (lambda)

        Performance:
        - Complexity: O(K) where K = number of classes
        - No ODE integration
        - No iterative refinement
        - Typical runtime: <0.001 seconds

        Examples
        --------
        M/M/1 queue (single server):
            >>> method = MFQMethod(sn_mm1, options)
            >>> result = method.solve()
            >>> Q = result.QN[0, 0]  # Queue length
            >>> W = result.RN[0, 0]  # Response time
            >>> print(f"L = {Q:.4f}, W = {W:.4f}")

        M/M/c queue (multiple servers):
            >>> method = MFQMethod(sn_mmc, options)  # 4 servers
            >>> result = method.solve()
            >>> U = result.UN[0, 0]  # Per-server utilization
            >>> print(f"ρ = {U:.4f}")  # Should be < 1

        Several open classes sharing the server are refused
        (``LINE:unsupported:Topology``); use method 'mfq.prio'.
        """
        # One open class only: each class is solved as a fluid queue of its own,
        # so several open classes sharing the server would each be analysed as
        # if alone (MATLAB solver_mfq, JAR MFQAnalyzer and C++ fluid_mfq refuse
        # the same model).
        n_open = self._count_open_arriving_classes()
        if n_open > 1:
            raise LineUnsupportedError(
                "MFQ solves one open class at a single queue; this model has %d open classes "
                "sharing the server, which MFQ would analyse as if each were alone. Use the "
                "priority MFQ (method 'mfq.prio') or another fluid method." % n_open,
                error_id='LINE:unsupported:Topology')

        start_time = time.time()

        try:
            # Extract queue parameters
            params = self._extract_queue_parameters()

            # Solve queue (use analytical M/M/c or BUTools if available)
            QN, UN, RN, TN = self._solve_queue(params)

            # THE CLOSED FORM IS ONE ROW; THE TABLE HAS ONE PER STATION. Returning
            # the 1 x K block unexpanded put the queue's own metrics on station 0,
            # which for a Source -> Queue -> Sink model is the SOURCE: the table
            # read QLen 1.0, Util 0.5, RespT 2.0 against "S" and zeros against
            # "Q". The JAR and C++ both place them on the queue station and leave
            # the source carrying only the arrival rate as its throughput.
            QN, UN, RN, TN = self._to_station_table(QN, UN, RN, TN, params)

            # Compute cycle and system throughput metrics
            CN = np.sum(RN, axis=0, keepdims=True) if RN.size > 0 else np.zeros((1, 1))
            XN = np.mean(TN, axis=0, keepdims=True) if TN.size > 0 else np.zeros((1, 1))

            # Build result
            result = FLDResult(
                QN=QN,
                UN=UN,
                RN=RN,
                TN=TN,
                CN=CN,
                XN=XN,
                iterations=1,
                method='mfq',
            )

            # ArvR is derived from the throughputs by the same helper every other
            # fluid branch uses; leaving AN unset made the table fall back to a
            # different derivation and report an arrival rate AT THE SOURCE,
            # where MATLAB, the JAR and C++ all report 0.
            from ....api.sn.getters import sn_get_arvr_from_tput
            try:
                result.AN = sn_get_arvr_from_tput(self.sn, TN)
            except AttributeError:
                pass  # a partial struct (e.g. a unit-test mock) lacks the routing fields; AN stays unset

            result.runtime = time.time() - start_time
            return result

        except Exception as e:
            if self.options.verbose:
                print(f"MFQ method error: {e}")
            raise

    def _to_station_table(self, QN, UN, RN, TN, params):
        """Lift the single-queue row onto the (nstations x nclasses) table.

        The queue station carries QLen/Util/RespT and its throughput; the source
        station carries the arrival rate as its throughput and nothing else,
        which is what SolverFluid (JAR) and solver_fluid.h (C++) both report.
        """
        nst = int(getattr(self.sn, 'nstations', 1) or 1)
        queue_st = params.get('queue_st')
        source_st = params.get('source_st')
        if nst <= 1 or queue_st is None:
            return QN, UN, RN, TN
        K = QN.shape[1]
        fQN, fUN = np.zeros((nst, K)), np.zeros((nst, K))
        fRN, fTN = np.zeros((nst, K)), np.zeros((nst, K))
        fQN[queue_st, :] = QN[0, :]
        fUN[queue_st, :] = UN[0, :]
        fRN[queue_st, :] = RN[0, :]
        fTN[queue_st, :] = TN[0, :]
        if source_st is not None:
            fTN[source_st, :] = TN[0, :]
        return fQN, fUN, fRN, fTN

    def _extract_queue_parameters(self) -> Dict:
        """Extract queue parameters from network structure.

        Returns:
            Dictionary with queue parameters (lambda, mu, c, nclasses)
        """
        # see _kb/06-solver-catalog.md (Fluid: "Fallback/utility numeric
        # methods") for why mu is read from the Queue row, not station 0
        from ....constants import SchedStrategy
        ext_val = getattr(SchedStrategy.EXT, 'value', SchedStrategy.EXT)
        source_st = None
        queue_st = None
        sched = getattr(self.sn, 'sched', None)
        for i in range(int(self.sn.nstations)):
            if isinstance(sched, dict):
                sch_i = sched.get(i, None)
            elif sched is not None and i < len(sched):
                sch_i = sched[i]
            else:
                sch_i = None
            is_source = sch_i is not None and getattr(sch_i, 'value', sch_i) == ext_val
            if is_source and source_st is None:
                source_st = i
            elif (not is_source) and queue_st is None:
                queue_st = i

        rates = np.asarray(self.sn.rates) if getattr(self.sn, 'rates', None) is not None else None

        # Arrival rate per class: the Source station's rate, else legacy field.
        lambda_arr = [0.5]
        if rates is not None and rates.size > 0 and source_st is not None:
            lambda_arr = np.atleast_2d(rates)[source_st, :].tolist()
        elif hasattr(self.sn, 'lambda_arr') and self.sn.lambda_arr is not None:
            lambda_arr = np.asarray(self.sn.lambda_arr).flatten().tolist()

        # Service rate per class: the queue station's rate (not the Source).
        mu_arr = [1.0]
        if rates is not None and rates.size > 0:
            r2 = np.atleast_2d(rates)
            row = queue_st if queue_st is not None else (r2.shape[0] - 1)
            mu_arr = r2[row, :].tolist()

        # Number of servers: from the identified queue station (not the Source,
        # whose nservers row also reads as finite in the struct).
        nservers = 1
        if hasattr(self.sn, 'nservers') and self.sn.nservers is not None:
            nservers_arr = np.asarray(self.sn.nservers).flatten()
            if queue_st is not None and queue_st < nservers_arr.size \
                    and np.isfinite(nservers_arr[queue_st]) and nservers_arr[queue_st] >= 1:
                nservers = int(nservers_arr[queue_st])
            else:
                for i, ns in enumerate(nservers_arr):
                    if i == source_st:
                        continue
                    if np.isfinite(ns) and ns >= 1:
                        nservers = int(ns)
                        break

        # Get number of classes
        nclasses = len(lambda_arr)

        return {
            'lambda_arr': lambda_arr,
            'mu_arr': mu_arr,
            'nservers': nservers,
            'nclasses': nclasses,
            'source_st': source_st,
            'queue_st': queue_st,
        }

    def _solve_queue(self, params: Dict) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Solve single queue using available methods.

        Args:
            params: Queue parameters dict

        Returns:
            Tuple of (QN, UN, RN, TN) performance metrics
        """
        # The Erlang-C closed form is the exponential case only. A class whose arrival
        # or service process has more than one phase is a Markov-modulated fluid queue
        # and goes to FluFluQueue, as in MATLAB solver_mfq.m and the JAR MFQAnalyzer;
        # answering it with Erlang-C once returned 1.0 for H2/M/1 against their 7.16.
        QN, UN, RN, TN = self._solve_mm_queue(params)
        for k in range(params['nclasses']):
            arr = self._class_proc(params.get('source_st'), k)
            srv = self._class_proc(params.get('queue_st'), k)
            if self._nphases(arr) > 1 or self._nphases(srv) > 1:
                QN[0, k], UN[0, k], RN[0, k], TN[0, k] = self._solve_fluflu(params, k, arr, srv)

        return QN, UN, RN, TN

    def _class_proc(self, st, k):
        """The (D0, D1) pair of class k at station st, or None when the struct holds none."""
        proc = getattr(self.sn, 'proc', None)
        if st is None or proc is None or st >= len(proc) or proc[st] is None:
            return None
        row = proc[st]
        if k >= len(row) or row[k] is None or len(row[k]) < 2:
            return None
        return row[k]

    @staticmethod
    def _nphases(D):
        return 0 if D is None else np.atleast_2d(np.asarray(D[0], dtype=float)).shape[0]

    @staticmethod
    def _to_butools(D, rate):
        """Fluid-queue (Q, R) of a process: Q = D0 + D1, R = diag(D1 e); a 1-phase one is Q = 0, R = rate."""
        if D is None or np.atleast_2d(np.asarray(D[0], dtype=float)).shape[0] == 1:
            return np.zeros((1, 1)), np.array([[rate]])
        D0 = np.atleast_2d(np.asarray(D[0], dtype=float))
        D1 = np.atleast_2d(np.asarray(D[1], dtype=float))
        return D0 + D1, np.diag(D1.sum(axis=1))

    def _solve_fluflu(self, params, k, arr, srv):
        """QLen, Util, RespT, Tput of class k from the first fluid and sojourn moments of FluFluQueue."""
        from ....lib.thirdparty.butools.queues.flufluqueue import FluFluQueue
        if params['nservers'] > 1:
            raise LineUnsupportedValueError(
                f"MFQ requires c=1 for a non-exponential process; the queue has c={params['nservers']}",
                error_id='LINE:unsupported:MultiServer')
        lam = float(params['lambda_arr'][k])
        mu = float(params['mu_arr'][k])
        if lam / mu >= 1.0:
            return np.inf, 1.0, np.inf, lam
        Qin, Rin = self._to_butools(arr, lam)
        Qout, Rout = self._to_butools(srv, mu)
        prec = max(float(getattr(self.options, 'tol', 1e-14) or 1e-14), 1e-14)
        res = FluFluQueue(Qin, Rin, Qout, Rout, srv0stop=True,
                          numFluidMoments=2, numSojournMoments=2, prec=prec)
        L = float(np.asarray(res.fluidMoments).flatten()[0])
        W = float(np.asarray(res.sojournMoments).flatten()[0])
        X = L / W if W > 1e-14 else lam
        return L, min(1.0, lam / mu), W, X

    def _solve_mm_queue(self, params: Dict) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Solve M/M/c queue analytically.

        Uses Erlang-C formula and steady-state equations.

        Args:
            params: Queue parameters

        Returns:
            Tuple of (QN, UN, RN, TN) metrics (1 station x K classes)
        """
        nclasses = params['nclasses']
        nservers = params['nservers']
        lambda_arr = np.asarray(params['lambda_arr']).flatten()
        mu_arr = np.asarray(params['mu_arr']).flatten()

        # Ensure mu_arr has same size as lambda_arr
        if len(mu_arr) < len(lambda_arr):
            mu_arr = np.concatenate([mu_arr, np.ones(len(lambda_arr) - len(mu_arr))])

        QN = np.zeros((1, nclasses))
        UN = np.zeros((1, nclasses))
        RN = np.zeros((1, nclasses))
        TN = np.zeros((1, nclasses))

        # Compute metrics per class
        for k in range(nclasses):
            lambda_k = lambda_arr[k] if k < len(lambda_arr) else 0.5
            mu_k = mu_arr[k] if k < len(mu_arr) else 1.0

            # Utilization per server
            rho = lambda_k / (nservers * mu_k)

            if rho >= 1.0:
                # Unstable system - use heavy traffic approximation
                QN[0, k] = np.inf
                UN[0, k] = 1.0
                RN[0, k] = np.inf
                TN[0, k] = lambda_k
            else:
                # Erlang-C formula for M/M/c
                erlang_c = self._erlang_c(lambda_k, mu_k, nservers)

                # Waiting queue length (customers waiting, not in service)
                lq = erlang_c * rho / (1.0 - rho) if (1.0 - rho) > 1e-10 else 0.0

                # Total queue length: L = Lq + lambda/mu (Little's law, in-service jobs)
                l_system = lq + lambda_k / mu_k if mu_k > 0 else 0.0
                QN[0, k] = l_system

                # Utilization per server
                UN[0, k] = lambda_k / (nservers * mu_k) if mu_k > 0 else 0.0

                # Response time (waiting + service)
                wq = lq / lambda_k if lambda_k > 1e-10 else 0.0
                rs = 1.0 / mu_k if mu_k > 0 else 0.0
                RN[0, k] = wq + rs

                # Throughput
                TN[0, k] = lambda_k

        return QN, UN, RN, TN

    def _erlang_c(self, lambda_val: float, mu: float, c: int) -> float:
        """Compute Erlang-C formula Pw = (Acˆc/c!) / (Acˆc/c! + (1-A/c)*sum(Acˆi/i! for i=0..c-1))

        Args:
            lambda_val: Arrival rate
            mu: Service rate per server
            c: Number of servers

        Returns:
            Probability of waiting (Erlang-C)
        """
        A = lambda_val / mu  # Traffic intensity

        if A >= c:
            # Unstable - return 1.0
            return 1.0

        # Compute numerator: A^c / c!
        ac_fact = np.power(A, c) / math.factorial(c)

        # Compute denominator sum: sum(A^i / i!) for i=0..c-1
        sum_ai = 0.0
        for i in range(c):
            sum_ai += np.power(A, i) / math.factorial(i)

        # Add A^c / c! term
        denom = ac_fact + (1.0 - A / c) * sum_ai

        # Erlang-C
        if denom > 1e-10:
            pw = ac_fact / denom
        else:
            pw = 0.0

        return np.clip(pw, 0.0, 1.0)


def solve_mfq(sn, options: Optional[SolverFLDOptions] = None) -> FLDResult:
    """Convenience function to solve using MFQ method.

    Args:
        sn: Compiled NetworkStruct (must be single-queue)
        options: SolverFLDOptions

    Returns:
        FLDResult

    Raises:
        ValueError: If topology is not single-queue
    """
    if options is None:
        options = SolverFLDOptions(method='mfq')

    method = MFQMethod(sn, options)
    return method.solve()

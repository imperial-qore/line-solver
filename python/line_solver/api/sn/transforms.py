"""
SN transform functions.

Native Python implementations of network structure transformation and
parameter extraction functions.

Port from:
    - /matlab/src/api/sn/sn_get_*.m
    - /matlab/src/api/sn/sn_set_*.m
    - /matlab/src/api/sn/sn_refresh_*.m
"""

import numpy as np
import scipy.sparse as sp
from typing import Optional, Dict, Any, Tuple, List, NamedTuple
from dataclasses import dataclass

from .network_struct import NetworkStruct, NodeType, SchedStrategy


def get_chain_for_class(chains: np.ndarray, class_idx: int) -> int:
    """
    Get the chain ID that a class belongs to.

    Handles both 1D and 2D chain formats:
    - 1D: chains[class_idx] = chain_id
    - 2D: chains[chain_id, class_idx] > 0 if class in chain

    Args:
        chains: Chain membership array (1D or 2D)
        class_idx: Index of the class

    Returns:
        Chain ID, or -1 if not found
    """
    if chains is None or chains.size == 0:
        return -1

    chains_arr = np.asarray(chains)
    if chains_arr.ndim == 1:
        # 1D format: chains[k] = chain_id for class k
        if class_idx < len(chains_arr):
            return int(chains_arr[class_idx])
        return -1
    elif chains_arr.ndim == 2:
        # 2D format: chains[c, k] > 0 means class k is in chain c
        if class_idx < chains_arr.shape[1]:
            chain_ids = np.where(chains_arr[:, class_idx] > 0)[0]
            if len(chain_ids) > 0:
                return int(chain_ids[0])
        return -1
    return -1


class ProductFormParams(NamedTuple):
    """Result of sn_get_product_form_params calculation."""
    lam: np.ndarray       # Arrival rates for open classes (1, R)
    D: np.ndarray         # Service demands at queueing stations (Mq, R)
    N: np.ndarray         # Population vector (1, R)
    Z: np.ndarray         # Think times at delay stations (1, R)
    mu: np.ndarray        # Load-dependent scaling factors (Mq, Nmax)
    S: np.ndarray         # Number of servers at queueing stations (Mq,)
    V: np.ndarray         # Visit ratios (M, R)


def sn_get_product_form_params(sn: NetworkStruct) -> ProductFormParams:
    """
    Extract standard product-form parameters from the network structure.

    Extracts class-level parameters from a network structure for
    use in product-form queueing network analysis.

    Args:
        sn: NetworkStruct object

    Returns:
        ProductFormParams containing:
            - lam: Arrival rates for open classes
            - D: Service demands at queueing stations
            - N: Population vector
            - Z: Think times (service demands at delay stations)
            - mu: Load-dependent service capacity scaling factors
            - S: Number of servers at queueing stations
            - V: Visit ratios

    References:
        MATLAB: matlab/src/api/sn/sn_get_product_form_params.m
    """
    R = sn.nclasses
    N = sn.njobs.flatten() if sn.njobs is not None else np.zeros(R)

    # Find node types
    queue_indices = []
    delay_indices = []
    source_index = None

    for i, nt in enumerate(sn.nodetype):
        if nt == NodeType.QUEUE:
            queue_indices.append(i)
        elif nt == NodeType.DELAY:
            delay_indices.append(i)
        elif nt == NodeType.SOURCE:
            source_index = i

    Mq = len(queue_indices)
    Mz = len(delay_indices)

    # Initialize outputs
    lam = np.zeros(R)
    S = np.ones(Mq)

    # Get arrival rates for open classes
    if source_index is not None and sn.rates is not None:
        source_station = int(sn.nodeToStation[source_index]) if source_index < len(sn.nodeToStation) else -1
        if source_station >= 0 and source_station < sn.rates.shape[0]:
            for r in range(R):
                if np.isinf(N[r]) and r < sn.rates.shape[1]:
                    lam[r] = sn.rates[source_station, r]

    # Get number of servers
    for i, qi in enumerate(queue_indices):
        station_idx = int(sn.nodeToStation[qi]) if qi < len(sn.nodeToStation) else -1
        if station_idx >= 0 and sn.nservers is not None and station_idx < len(sn.nservers):
            S[i] = sn.nservers.flatten()[station_idx]

    # Compute service demands D
    Nct = np.sum(N[np.isfinite(N)])
    max_servers = max(int(np.max(S[np.isfinite(S)])) if len(S) > 0 and np.any(np.isfinite(S)) else 1, 1)
    D = np.zeros((max(Mq, 1), R))
    mu = np.ones((max(Mq, 1), int(Nct) + max_servers))

    if sn.rates is not None and sn.visits:
        for ist in range(Mq):
            qi = queue_indices[ist]
            station_idx = int(sn.nodeToStation[qi]) if qi < len(sn.nodeToStation) else -1
            stateful_idx = int(sn.nodeToStateful[qi]) if qi < len(sn.nodeToStateful) else -1

            for r in range(R):
                # Find chain containing class r
                chain_id = get_chain_for_class(sn.chains, r)

                if chain_id >= 0 and chain_id in sn.visits:
                    visits = sn.visits[chain_id]
                    if (station_idx >= 0 and station_idx < sn.rates.shape[0] and
                            r < sn.rates.shape[1] and sn.rates[station_idx, r] > 0):
                        if stateful_idx >= 0 and stateful_idx < visits.shape[0] and r < visits.shape[1]:
                            visit_ratio = visits[stateful_idx, r]
                            rate = sn.rates[station_idx, r]
                            # Normalize by reference station visit ratio (like MATLAB)
                            ref_visit_ratio = 1.0
                            if sn.refclass is not None and sn.refstat is not None and sn.stationToStateful is not None:
                                refclass_c = int(sn.refclass.flatten()[chain_id]) if chain_id < len(sn.refclass.flatten()) else -1
                                if refclass_c >= 0:
                                    # the reference-class demand normalization is a chain-level gauge
                                    refstat_r = int(sn.refstat.flatten()[refclass_c])  # chain anchor: the reference class's own station
                                    if refstat_r >= 0 and refstat_r < len(sn.stationToStateful):
                                        refstat_stateful = int(sn.stationToStateful[refstat_r])
                                        if refstat_stateful >= 0 and refstat_stateful < visits.shape[0] and refclass_c < visits.shape[1]:
                                            ref_visit_ratio = visits[refstat_stateful, refclass_c]
                            D[ist, r] = (visit_ratio / rate / ref_visit_ratio) if rate > 0 and ref_visit_ratio > 0 else 0

            # Set mu scaling for multi-server
            if station_idx >= 0 and sn.nservers is not None:
                nserv = sn.nservers.flatten()[station_idx] if station_idx < len(sn.nservers.flatten()) else 1
                for n in range(mu.shape[1]):
                    mu[ist, n] = min(n + 1, nserv)

    # Compute think times Z
    Z = np.zeros(R)
    if sn.rates is not None and sn.visits:
        for ist in range(Mz):
            di = delay_indices[ist]
            station_idx = int(sn.nodeToStation[di]) if di < len(sn.nodeToStation) else -1
            stateful_idx = int(sn.nodeToStateful[di]) if di < len(sn.nodeToStateful) else -1

            for r in range(R):
                chain_id = get_chain_for_class(sn.chains, r)

                if chain_id >= 0 and chain_id in sn.visits:
                    visits = sn.visits[chain_id]
                    if (station_idx >= 0 and station_idx < sn.rates.shape[0] and
                            r < sn.rates.shape[1] and sn.rates[station_idx, r] > 0):
                        if stateful_idx >= 0 and stateful_idx < visits.shape[0] and r < visits.shape[1]:
                            visit_ratio = visits[stateful_idx, r]
                            rate = sn.rates[station_idx, r]
                            # Normalize by reference station visit ratio (like MATLAB)
                            ref_visit_ratio = 1.0
                            if sn.refclass is not None and sn.refstat is not None and sn.stationToStateful is not None:
                                refclass_c = int(sn.refclass.flatten()[chain_id]) if chain_id < len(sn.refclass.flatten()) else -1
                                if refclass_c >= 0:
                                    # the reference-class demand normalization is a chain-level gauge
                                    refstat_r = int(sn.refstat.flatten()[refclass_c])  # chain anchor: the reference class's own station
                                    if refstat_r >= 0 and refstat_r < len(sn.stationToStateful):
                                        refstat_stateful = int(sn.stationToStateful[refstat_r])
                                        if refstat_stateful >= 0 and refstat_stateful < visits.shape[0] and refclass_c < visits.shape[1]:
                                            ref_visit_ratio = visits[refstat_stateful, refclass_c]
                            Z[r] += (visit_ratio / rate / ref_visit_ratio) if rate > 0 and ref_visit_ratio > 0 else 0

    # Compute total visits
    V = np.zeros((sn.nstations, R))
    if sn.visits:
        for chain_id, visits in sn.visits.items():
            if isinstance(visits, np.ndarray):
                for sf in range(min(visits.shape[0], sn.nstateful)):
                    station_idx = int(sn.statefulToStation[sf]) if sf < len(sn.statefulToStation) else -1
                    if station_idx >= 0 and station_idx < V.shape[0]:
                        for r in range(min(visits.shape[1], R)):
                            V[station_idx, r] += visits[sf, r]

    # Clean up NaN values
    D = np.nan_to_num(D, nan=0.0)
    Z = np.nan_to_num(Z, nan=0.0)

    return ProductFormParams(lam, D, N, Z, mu, S, V)


def sn_get_residt_from_respt(
    sn: NetworkStruct,
    RN: np.ndarray,
    WH: Optional[Dict] = None
) -> np.ndarray:
    """
    Compute residence times from response times.

    Converts response times to residence times by accounting
    for visit ratios at each station.

    Args:
        sn: NetworkStruct object
        RN: Average response times (M, K)
        WH: Residence time handles (optional)

    Returns:
        WN: Average residence times (M, K)

    References:
        MATLAB: matlab/src/api/sn/sn_get_residt_from_respt.m
    """
    M = sn.nstations
    K = sn.nclasses
    WN = np.zeros((M, K))

    # see _kb/03-api-layer.md for rationale
    V = np.zeros((M, K))
    visits_obj = getattr(sn, 'visits', None)
    if visits_obj is not None and len(visits_obj) > 0:
        if isinstance(visits_obj, dict):
            visit_matrices = list(visits_obj.values())
        elif isinstance(visits_obj, np.ndarray):
            if visits_obj.dtype == object:
                visit_matrices = [entry for entry in visits_obj.flat if entry is not None]
            else:
                visit_matrices = [visits_obj]
        elif isinstance(visits_obj, (list, tuple)):
            visit_matrices = list(visits_obj)
        else:
            visit_matrices = [visits_obj]

        stateful_to_station = getattr(sn, 'statefulToStation', None)
        if stateful_to_station is None or len(stateful_to_station) == 0:
            stateful_to_station = np.arange(M)
        else:
            stateful_to_station = np.asarray(stateful_to_station).flatten()

        for visits in visit_matrices:
            if visits is None:
                continue

            visits = np.asarray(visits)
            if visits.ndim == 1:
                visits = visits.reshape((-1, 1))

            for sf in range(visits.shape[0]):
                station_idx = -1
                if sf < len(stateful_to_station):
                    mapped_idx = int(stateful_to_station[sf])
                    if 0 <= mapped_idx < M:
                        station_idx = mapped_idx
                if 0 <= station_idx < M:
                    cols = min(visits.shape[1], K)
                    V[station_idx, :cols] += visits[sf, :cols]

    for ist in range(M):
        for k in range(K):
            if WH is not None and (ist, k) in WH and WH[(ist, k)].get('disabled', False):
                WN[ist, k] = np.nan
            elif RN is not None and ist < RN.shape[0] and k < RN.shape[1] and RN[ist, k] > 0:
                if RN[ist, k] < 1e-14:
                    WN[ist, k] = RN[ist, k]
                else:
                    # Find chain containing class k
                    chain_id = get_chain_for_class(sn.chains, k)

                    # Get reference station for class k
                    refstat_k = int(sn.refstat.flatten()[k]) if sn.refstat is not None and k < len(sn.refstat.flatten()) else 0

                    # see _kb/03-api-layer.md for rationale

                    # Get refclass for this chain
                    refclass = -1
                    if chain_id >= 0 and hasattr(sn, 'refclass') and sn.refclass is not None:
                        refclass_arr = np.asarray(sn.refclass).flatten()
                        if chain_id < len(refclass_arr):
                            refclass = int(refclass_arr[chain_id])

                    # see _kb/03-api-layer.md for rationale
                    use_refclass = False
                    if refclass >= 0 and refclass < V.shape[1] and refstat_k < V.shape[0]:
                        # Check if refclass has non-zero visits at reference station
                        if V[refstat_k, refclass] > 1e-10:
                            use_refclass = True

                    if use_refclass:
                        # Use just the reference class (matches MATLAB when refclass > 0 and has visits)
                        refclass_list = [refclass]
                    elif chain_id is not None and sn.inchain is not None and chain_id in sn.inchain:
                        # Fallback to all classes in chain
                        refclass_list = list(sn.inchain[chain_id])
                    else:
                        refclass_list = [k]  # fallback to single class

                    # Sum visits at reference station for refclass(es)
                    ref_visits_sum = 0.0
                    if refstat_k < V.shape[0]:
                        for rc in refclass_list:
                            if rc < V.shape[1]:
                                ref_visits_sum += V[refstat_k, rc]

                    if ref_visits_sum > 0:
                        WN[ist, k] = RN[ist, k] * V[ist, k] / ref_visits_sum

    # Clean up (preserve Inf: saturated open stations report unbounded times)
    WN[np.isnan(WN)] = 0.0
    WN[WN < 1e-12] = 0.0

    return WN


def sn_get_state_aggr(sn: NetworkStruct) -> Dict[int, np.ndarray]:
    """
    Get aggregated state representation.

    For every stateful node, decodes its initial state vector (buffer, phases,
    local variables) into the per-class job counts through
    State.toMarginalAggr, as MATLAB does.

    Args:
        sn: NetworkStruct object

    Returns:
        Dictionary mapping stateful node index to aggregated state (nir),
        one row per state row.

    References:
        MATLAB: matlab/src/api/sn/sn_get_state_aggr.m
    """
    from ..state.marginal import toMarginalAggr

    state_aggr = {}
    if sn.state is None:
        return state_aggr

    items = enumerate(sn.state) if isinstance(sn.state, (list, tuple)) else sn.state.items()
    for isf, state in items:
        if state is None:
            continue
        ind = int(sn.statefulToNode[isf])
        _, nir = toMarginalAggr(sn, ind, np.atleast_2d(np.asarray(state, dtype=float)))
        state_aggr[isf] = np.asarray(nir, dtype=float)

    return state_aggr


# ============================================================================
# Set functions - modify NetworkStruct in place
# ============================================================================

def sn_set_arrival(
    sn: NetworkStruct,
    class_idx: int,
    rate: float,
    scv: float = 1.0,
    auto_refresh: bool = False
) -> NetworkStruct:
    """
    Set the arrival rate (and SCV) of a class at the Source station.

    Args:
        sn: NetworkStruct object (modified in place)
        class_idx: Class index (0-based)
        rate: Arrival rate
        scv: Squared coefficient of variation (default 1.0)
        auto_refresh: If True, refresh the process fields of the Source
            (default False)

    Returns:
        The modified NetworkStruct

    Raises:
        ValueError: if the network has no Source station

    References:
        MATLAB: matlab/src/api/sn/sn_set_arrival.m
    """
    nodetype = np.asarray([nt.value if hasattr(nt, 'value') else nt for nt in sn.nodetype])
    source_idx = np.where(nodetype == NodeType.SOURCE.value)[0]
    if len(source_idx) == 0:
        raise ValueError('sn_set_arrival: No Source station found in network')

    station_idx = int(sn.nodeToStation[source_idx[0]])

    return sn_set_service(sn, station_idx, class_idx, rate, scv, auto_refresh)


def sn_set_service(
    sn: NetworkStruct,
    station_idx: int,
    class_idx: int,
    rate: float,
    scv: float = 1.0,
    auto_refresh: bool = False
) -> NetworkStruct:
    """
    Set service rate for a class at a station.

    Args:
        sn: NetworkStruct object (modified in place)
        station_idx: Station index (0-based)
        class_idx: Class index (0-based)
        rate: Service rate
        scv: Squared coefficient of variation (default 1.0 for exponential)
        auto_refresh: If True, refresh the process fields of the (station,
            class) pair through sn_refresh_process_fields (default False)

    Returns:
        The modified NetworkStruct

    References:
        MATLAB: matlab/src/api/sn/sn_set_service.m
    """
    if scv is None:
        scv = 1.0
    if sn.rates is None:
        sn.rates = np.zeros((sn.nstations, sn.nclasses))
    if sn.scv is None:
        sn.scv = np.ones((sn.nstations, sn.nclasses))

    sn.rates[station_idx, class_idx] = rate
    sn.scv[station_idx, class_idx] = scv

    if auto_refresh:
        from .utils import sn_refresh_process_fields
        sn = sn_refresh_process_fields(sn, station_idx, class_idx)

    return sn


def _sn_set_cell(container, ist: int, r: int, value, M: int, K: int):
    """Set cell [ist][r] of a station x class container (nested list or dict)."""
    if container is None:
        container = [[None] * K for _ in range(M)]
    if isinstance(container, dict):
        if ist not in container or container[ist] is None:
            container[ist] = {}
        container[ist][r] = value
        return container
    while len(container) <= ist:
        container.append([None] * K)
    if container[ist] is None:
        container[ist] = [None] * K
    while len(container[ist]) <= r:
        container[ist].append(None)
    container[ist][r] = value
    return container


def sn_set_service_coc(
    sn: NetworkStruct,
    station_idx: int,
    class_idx: int,
    rate: float,
    scv: Optional[float] = None
) -> NetworkStruct:
    """
    Set the service process of a class at a station from its rate and SCV,
    rebuilding the process representation (change-of-class variant).

    Port of matlab/src/api/infer/sn_set_service_coc.m: besides sn.rates and
    sn.scv it refits the service process as Exp (|scv-1| < 1e-10), Erlang-k
    with k = ceil(1/scv) (scv < 1) or 2-phase HyperExp (scv > 1, falling back
    to Exp when the moment fit is infeasible), and rewrites sn.proc, procid,
    phases, phasessz, phaseshift, mu, phi and pie for that station-class.

    Args:
        sn: NetworkStruct object (modified in place and returned)
        station_idx: Station index (0-based)
        class_idx: Class index (0-based)
        rate: Service rate
        scv: Squared coefficient of variation (default 1.0)

    Returns:
        The updated NetworkStruct.
    """
    from ..mam.map_analysis import map_exponential, map_erlang, map_hyperexp, map_pie
    from ...constants import ProcessType

    if scv is None:
        scv = 1.0

    if sn.rates is None:
        sn.rates = np.zeros((sn.nstations, sn.nclasses))
    if sn.scv is None:
        sn.scv = np.ones((sn.nstations, sn.nclasses))
    sn.rates[station_idx, class_idx] = rate
    sn.scv[station_idx, class_idx] = scv

    if np.isnan(rate) or rate <= 0 or np.isinf(rate):
        return sn

    meanVal = 1.0 / rate

    if np.isnan(scv) or abs(scv - 1.0) < 1e-10:
        MAP = map_exponential(meanVal)
        nPhases = 1
        procType = ProcessType.EXP
    elif scv < 1.0:
        k = max(1, int(np.ceil(1.0 / scv)))
        MAP = map_erlang(meanVal, k)
        nPhases = k
        procType = ProcessType.ERLANG
    else:
        MAP = map_hyperexp(meanVal, scv)
        if MAP is not None:
            nPhases = 2
            procType = ProcessType.HYPEREXP
        else:
            MAP = map_exponential(meanVal)
            nPhases = 1
            procType = ProcessType.EXP

    D0 = np.atleast_2d(np.asarray(MAP[0], dtype=float))
    D1 = np.atleast_2d(np.asarray(MAP[1], dtype=float))

    M = sn.nstations
    K = sn.nclasses
    sn.proc = _sn_set_cell(sn.proc, station_idx, class_idx, [D0, D1], M, K)
    if sn.procid is None:
        sn.procid = np.empty((M, K), dtype=object)
        sn.procid.fill(ProcessType.EXP)
    sn.procid[station_idx, class_idx] = procType
    if getattr(sn, 'isph', None) is not None:
        sn.isph[station_idx, class_idx] = True

    if sn.phases is None:
        sn.phases = np.ones((M, K))
    sn.phases[station_idx, class_idx] = nPhases
    if sn.phasessz is None:
        sn.phasessz = np.ones((M, K), dtype=int)
    elif not np.issubdtype(np.asarray(sn.phasessz).dtype, np.integer):
        sn.phasessz = np.asarray(sn.phasessz).astype(int)
    sn.phasessz[station_idx, class_idx] = max(nPhases, 1)

    if sn.phaseshift is None:
        sn.phaseshift = np.zeros((M, K + 1), dtype=int)
    elif not np.issubdtype(np.asarray(sn.phaseshift).dtype, np.integer):
        sn.phaseshift = np.asarray(sn.phaseshift).astype(int)
    cumSum = 0
    sn.phaseshift[station_idx, 0] = 0
    for c in range(K):
        cumSum += int(sn.phasessz[station_idx, c])
        if c + 1 < sn.phaseshift.shape[1]:
            sn.phaseshift[station_idx, c + 1] = cumSum

    sn.mu = _sn_set_cell(sn.mu, station_idx, class_idx, -np.diag(D0).copy(), M, K)

    phiVec = np.zeros(nPhases)
    for i in range(nPhases):
        d1RowSum = float(np.sum(D1[i, :]))
        d0Diag = -D0[i, i]
        if d0Diag != 0:
            phiVec[i] = d1RowSum / d0Diag
    sn.phi = _sn_set_cell(sn.phi, station_idx, class_idx, phiVec, M, K)

    sn.pie = _sn_set_cell(sn.pie, station_idx, class_idx,
                          np.asarray(map_pie(D0, D1), dtype=float).ravel(), M, K)

    return sn


def sn_set_servers(
    sn: NetworkStruct,
    station_idx: int,
    nservers: int
) -> None:
    """
    Set number of servers at a station.

    Args:
        sn: NetworkStruct object (modified in place)
        station_idx: Station index (0-based)
        nservers: Number of servers

    References:
        MATLAB: matlab/src/api/sn/sn_set_servers.m
    """
    if sn.nservers is None:
        sn.nservers = np.ones(sn.nstations)

    nservers_flat = sn.nservers.flatten()
    if station_idx < len(nservers_flat):
        nservers_flat[station_idx] = nservers
        sn.nservers = nservers_flat.reshape(sn.nservers.shape)


def sn_set_population(
    sn: NetworkStruct,
    class_idx: int,
    njobs: float,
    auto_refresh: bool = False
) -> NetworkStruct:
    """
    Set population for a class.

    Args:
        sn: NetworkStruct object (modified in place)
        class_idx: Class index (0-based)
        njobs: Number of jobs (inf for open class)
        auto_refresh: If True, refresh the visits (default False)

    Returns:
        The modified NetworkStruct

    References:
        MATLAB: matlab/src/api/sn/sn_set_population.m
    """
    if sn.njobs is None:
        sn.njobs = np.zeros(sn.nclasses)

    njobs_flat = sn.njobs.flatten()
    njobs_flat[class_idx] = njobs
    sn.njobs = njobs_flat.reshape(sn.njobs.shape)

    # Update nclosedjobs as sum of finite populations
    sn.nclosedjobs = np.sum(njobs_flat[np.isfinite(njobs_flat)])

    if auto_refresh:
        sn_refresh_visits(sn)

    return sn


def sn_set_priority(
    sn: NetworkStruct,
    class_idx: int,
    priority: int
) -> None:
    """
    Set priority for a class.

    Args:
        sn: NetworkStruct object (modified in place)
        class_idx: Class index (0-based)
        priority: Priority level (lower = more priority; 0 is highest)

    References:
        MATLAB: matlab/src/api/sn/sn_set_priority.m
    """
    if sn.classprio is None:
        sn.classprio = np.zeros(sn.nclasses)

    prio_flat = sn.classprio.flatten()
    if class_idx < len(prio_flat):
        prio_flat[class_idx] = priority
        sn.classprio = prio_flat.reshape(sn.classprio.shape)


def sn_set_routing(
    sn: NetworkStruct,
    rt: np.ndarray,
    auto_refresh: bool = False
) -> NetworkStruct:
    """
    Replace the stateful-indexed routing matrix of the network.

    Args:
        sn: NetworkStruct object (modified in place)
        rt: Routing matrix ((nstateful*nclasses) x (nstateful*nclasses))
        auto_refresh: If True, refresh the visits (default False)

    Returns:
        The modified NetworkStruct

    References:
        MATLAB: matlab/src/api/sn/sn_set_routing.m
    """
    sn.rt = rt

    if auto_refresh:
        sn_refresh_visits(sn)

    return sn


# ============================================================================
# Refresh functions - recompute derived quantities
# ============================================================================

def _sn_has_server_types(sn: NetworkStruct, ist: int) -> bool:
    """True when the station declares heterogeneous server types, whose rates live in nodeparam."""
    param = None
    if getattr(sn, 'nodeparam', None) is not None:
        ind = int(sn.stationToNode[ist])
        try:
            param = sn.nodeparam[ind]
        except (KeyError, IndexError, TypeError):
            param = None
    if param is None:
        return False
    n = param.get('nservertypes', 0) if isinstance(param, dict) else getattr(param, 'nservertypes', 0)
    return bool(n) and int(n) > 0


def _chain_seeds(sn, classes_in_chain, stateful: bool) -> List[int]:
    """Chain-local positions refpos*nIC+k of the chain classes holding jobs at their reference station:
    a populated closed class, or an open class with a finite positive arrival rate at its source. Each
    class is seeded at its OWN reference station, since classes within a chain may name different ones.
    Positions are stateful indices when `stateful`, node indices otherwise."""
    nIC = len(classes_in_chain)
    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    refstat = np.asarray(sn.refstat).flatten()
    seeds = []
    for k, r in enumerate(classes_in_chain):
        r = int(r)
        refst = int(refstat[r])
        if np.isinf(njobs[r]):
            rate = sn.rates[refst, r]
            held = np.isfinite(rate) and rate > 0
        else:
            held = njobs[r] > 0
        if held:
            refpos = int(sn.stationToStateful[refst]) if stateful else int(sn.stationToNode[refst])
            seeds.append(refpos * nIC + k)
    return seeds


def _retrieval_edges(sn, classes_in_chain, stateful: bool, retrieval=None) -> List[tuple]:
    """Extra reachability edges (from, to) between chain-local positions.

    A retrieval cache switches a read class into a per-item retrieval class inside the node, and rt does not
    carry that switch, so without these edges the retrieval classes look unreachable. `retrieval` maps a
    node index to its items x classes array (0-based out class, -1 none); it defaults to
    nodeparam[ind].retrieval_classes, which a model refresh builds only after the visits. Positions are
    statefulIdx*nIC+k when `stateful`, nodeIdx*nIC+k otherwise.
    """
    inchain = [int(r) for r in np.asarray(classes_in_chain).flatten()]
    nIC = len(inchain)
    edges = []
    for ind in range(sn.nnodes):
        if sn.nodetype is None or ind >= len(sn.nodetype) or sn.nodetype[ind] != NodeType.CACHE:
            continue
        rc = retrieval.get(ind) if retrieval is not None else None
        if rc is None and getattr(sn, 'nodeparam', None) is not None:
            cp = (sn.nodeparam.get(ind) if isinstance(sn.nodeparam, dict)
                  else (sn.nodeparam[ind] if ind < len(sn.nodeparam) else None))
            rc = getattr(cp, 'retrieval_classes', None)
        if rc is None:
            continue
        rc = np.atleast_2d(np.asarray(rc))
        if rc.size == 0:
            continue
        pos = int(np.asarray(sn.nodeToStateful).flatten()[ind]) if stateful else ind
        if pos < 0:
            continue
        for k, r in enumerate(inchain):
            if r >= rc.shape[1]:
                continue
            for out in np.unique(rc[rc[:, r] >= 0, r]):
                if int(out) in inchain:
                    edges.append((pos * nIC + k, pos * nIC + inchain.index(int(out))))
    return edges


def _chain_reachable(P: sp.csr_matrix, seeds: List[int], edges=()) -> np.ndarray:
    """States reachable from the seeds along nonzero routing entries and the extra edges; all states when
    there is no seed."""
    n = P.shape[0]
    reach = np.zeros(n, dtype=bool)
    if not seeds:
        reach[:] = True
        return reach
    P = sp.csr_matrix(P)
    extra = {}
    for a, b in edges:
        extra.setdefault(a, []).append(b)
    frontier = []
    for sd in seeds:
        if not reach[sd]:
            reach[sd] = True
            frontier.append(int(sd))
    while frontier:
        i = frontier.pop()
        row = P.indices[P.indptr[i]:P.indptr[i + 1]][P.data[P.indptr[i]:P.indptr[i + 1]] != 0]
        for j in list(row) + extra.get(i, []):
            if not reach[j]:
                reach[j] = True
                frontier.append(int(j))
    return reach


def _csr_fill_nan_rows(P: sp.csr_matrix) -> None:
    """
    Replace NaN routing entries with equal probabilities, in place, on CSR data.

    Sparse twin of the MATLAB per-row NaN fill in sn_refresh_visits.m: a Cache
    leaves its hit/miss routing NaN until the cache itself is solved, so the
    probability mass the row is missing is spread equally over its NaN entries.
    Structural zeros are never NaN, so only the stored entries need scanning.
    """
    if not np.isnan(P.data).any():
        return
    for row in range(P.shape[0]):
        s, e = P.indptr[row], P.indptr[row + 1]
        row_data = P.data[s:e]
        nan_mask = np.isnan(row_data)
        n_nan = int(nan_mask.sum())
        if n_nan == 0:
            continue
        non_nan_sum = row_data[~nan_mask].sum()
        remaining_prob = max(0.0, 1.0 - non_nan_sum)
        row_data[nan_mask] = remaining_prob / n_nan if remaining_prob > 0 else 0.0
    P.eliminate_zeros()


def _csr_normalize_rows(P: sp.csr_matrix, tol: float) -> np.ndarray:
    """
    Scale each row of a CSR matrix by its own sum, in place, and return the sums.

    Fork nodes route to every branch with probability 1, so their rows sum above
    1 and the chain is not stochastic; the original sums are returned so the
    caller can detect the fork rows and correct the visit ratios afterwards.
    """
    row_sums = np.asarray(P.sum(axis=1)).ravel()
    for row in range(P.shape[0]):
        rs = row_sums[row]
        if rs > tol:
            s, e = P.indptr[row], P.indptr[row + 1]
            P.data[s:e] /= rs
    return row_sums


def _csr_threshold_mask(P: sp.csr_matrix, tol: float) -> sp.csr_matrix:
    """
    Return the sparsity pattern of the entries of P that exceed tol.

    Sparse twin of the dense `P > tol`, which scipy rejects as inefficient for a
    nonzero scalar; structural zeros never exceed a positive tol, so only the
    stored entries need testing.
    """
    mask = P.copy()
    mask.data = (mask.data > tol).astype(np.int8)
    mask.eliminate_zeros()
    return mask


def sn_refresh_cacheqn_visits(sn: NetworkStruct) -> None:
    """
    Relabel every Cache node's self-switch with the split standing on the node,
    then refresh the visits derived from it.

    RESTORING THE HIT/MISS SPLIT IS NOT ENOUGH, BECAUSE THE VISITS ARE DERIVED
    FROM IT. `link()` lays down a uniform hit/miss split before any cache has
    been analyzed; a solver that writes `actualhitprob` back onto the node
    without this step leaves `rtnodes` -- and so `nodevisits` -- carrying that
    guess, and the node-level ResidT is then RespT times the wrong visit. Every
    MATLAB solver that writes a hit probability follows it with `refreshChains`
    for this reason, and the native analyzers relabel and call
    `sn_refresh_visits` inline (`solver_nc_cacheqn_analyzer`).

    Intended for the delegating bridges (`lang='java'`, `lang='cpp'`), which
    take the split from a foreign engine and must reproduce that refresh here.
    A cache whose node carries no split is left alone rather than zeroed: absent
    means the engine reported none, and the offered routing is then all there is.

    Args:
        sn: NetworkStruct object (modified in place)
    """
    if sn.rtnodes is None or sn.nodeparam is None:
        return

    from ..mc.dtmc import dtmc_stochcomp

    K = int(sn.nclasses)
    I = int(sn.nnodes)
    touched = False

    for ind in range(I):
        if sn.nodetype is None or ind >= len(sn.nodetype) or sn.nodetype[ind] != NodeType.CACHE:
            continue
        cp = (sn.nodeparam.get(ind) if isinstance(sn.nodeparam, dict)
              else (sn.nodeparam[ind] if ind < len(sn.nodeparam) else None))
        if cp is None:
            continue
        hitprob = getattr(cp, 'actualhitprob', None)
        missprob = getattr(cp, 'actualmissprob', None)
        if hitprob is None or missprob is None:
            continue
        # A retrieval system routes the read class into its retrieval classes as
        # well, so a two-way hit/miss rewrite of that row would DELETE them; its
        # own analyzer (da_cacheqn_retrieval) owns that routing. Test for a class
        # actually declared, NOT for the array's size: `retrieval_classes` is an
        # (items x classes) block of -1 sentinels on every ordinary cache, so a
        # size test skips every model and the refresh never runs at all.
        rc = getattr(cp, 'retrieval_classes', None)
        if rc is not None and np.any(np.asarray(rc) >= 0):
            continue
        hitprob = np.atleast_1d(hitprob).flatten()
        missprob = np.atleast_1d(missprob).flatten()
        # A delayed hit is a hit that waited: it leaves by the hit class, so the
        # branch probability is the sum. SolverMVA's retrieval analyzer splits
        # the same way when it writes the node.
        delayed = getattr(cp, 'actualdelayedhitprob', None)
        if delayed is not None:
            delayed = np.atleast_1d(delayed).flatten()
        hitclass = np.atleast_1d(getattr(cp, 'hitclass', [])).flatten().astype(int)
        missclass = np.atleast_1d(getattr(cp, 'missclass', [])).flatten().astype(int)

        for r in range(K):
            if r >= len(hitclass) or hitclass[r] < 0:
                continue
            if r >= len(hitprob) or not np.isfinite(hitprob[r]):
                continue
            ph = float(hitprob[r])
            if delayed is not None and r < len(delayed) and np.isfinite(delayed[r]):
                ph += float(delayed[r])
            pm = float(missprob[r]) if r < len(missprob) and np.isfinite(missprob[r]) else 1.0 - ph
            # In-place switch at the cache itself (getRoutingMatrix.m), not a hop to every connected node.
            sn.rtnodes[ind * K + r, :] = 0
            hc = hitclass[r]
            mc = missclass[r] if r < len(missclass) else -1
            if 0 <= hc < K:
                sn.rtnodes[ind * K + r, ind * K + hc] = ph
            if 0 <= mc < K:
                sn.rtnodes[ind * K + r, ind * K + mc] = pm
            touched = True

    if not touched:
        return

    stateful_nodes = [i for i in range(I)
                      if sn.isstateful is None or (i < len(sn.isstateful) and sn.isstateful[i])]
    idx = np.array([ind * K + k for ind in stateful_nodes for k in range(K)], dtype=int)
    new_rt = dtmc_stochcomp(sn.rtnodes, idx)
    sn.rt = new_rt
    if getattr(sn, 'rt_visits', None) is not None:
        sn.rt_visits = new_rt.copy()
    sn_refresh_visits(sn)


def sn_refresh_visits(sn: NetworkStruct) -> None:
    """
    Refresh visit ratios from routing matrix.

    Solves traffic equations to compute visit ratios at each
    station from the routing probability matrix.

    Args:
        sn: NetworkStruct object (modified in place)

    References:
        MATLAB: matlab/src/api/sn/sn_refresh_visits.m
    """
    if sn.rt is None:
        return

    from ..mc.dtmc import dtmc_solve_reducible, dtmc_solve

    FINE_TOL = 1e-10
    M = sn.nstateful  # rt is stateful-indexed (matches MATLAB: M = sn.nstateful)
    K = sn.nclasses
    N = sn.nnodes

    # see _kb/03-api-layer.md for rationale
    rt_for_visits = getattr(sn, 'rt_visits', None)
    if rt_for_visits is None:
        rt_for_visits = sn.rt

    # the per-chain routing matrices are slices of these, so sparsify once here
    # and keep sparse storage all the way to the DTMC solve
    rt_sparse = sp.csr_matrix(rt_for_visits)
    rtnodes_sparse = sp.csr_matrix(sn.rtnodes) if sn.rtnodes is not None else None

    # Initialize visits and nodevisits dictionaries
    sn.visits = {}
    sn.nodevisits = {}

    # classes in a chain may each name their own reference station, but the chain
    # visits admit a single gauge, so they are normalized at the chain anchor
    from .refstat_chain import sn_get_refstat_chain
    refstatchain = sn_get_refstat_chain(sn)

    # Process each chain
    for c in range(sn.nchains):
        if c not in sn.inchain:
            continue

        classes_in_chain = np.array([int(k) for k in sn.inchain[c]])
        nIC = len(classes_in_chain)

        # see _kb/03-api-layer.md for rationale
        chain_is_open = any(np.isinf(sn.njobs[k]) for k in classes_in_chain if k < len(sn.njobs))
        if chain_is_open and sn.rates is not None:
            # Find Source station index
            source_station_idx = None
            if hasattr(sn, 'nodetype') and sn.nodetype is not None:
                for _node_idx in range(len(sn.nodetype)):
                    if sn.nodetype[_node_idx] == NodeType.SOURCE:
                        if hasattr(sn, 'nodeToStation') and sn.nodeToStation is not None:
                            source_station_idx = int(sn.nodeToStation[_node_idx])
                        break
            if source_station_idx is not None and source_station_idx >= 0:
                chain_arv_rates = sn.rates[source_station_idx, classes_in_chain]
                chain_arv_rates = np.where(np.isnan(chain_arv_rates), 0, chain_arv_rates)
                if np.sum(chain_arv_rates) < FINE_TOL:
                    # All arrival rates are zero - set visits to 0
                    sn.visits[c] = np.zeros((M, K))
                    sn.nodevisits[c] = np.zeros((N, K))
                    continue

        # ========================================================================
        # STATION VISITS
        # ========================================================================

        # Extract chain-specific routing matrix
        # Pchain[i,j] = P[(ist-1)*nIC+ik, (ist-1)*nIC+ik'] for ist, ik, ist', ik'
        cols = np.zeros(M * nIC, dtype=int)
        for ist in range(M):
            for ik_idx, ik in enumerate(classes_in_chain):
                cols[(ist) * nIC + ik_idx] = (ist) * K + int(ik)

        if np.any(cols >= rt_for_visits.shape[1]):
            # Handle bounds checking
            cols = cols[cols < rt_for_visits.shape[1]]

        if len(cols) > 0:
            Pchain = sp.csr_matrix(rt_sparse[cols, :][:, cols])
        else:
            Pchain = sp.csr_matrix((0, 0))

        # Match MATLAB sn_refresh_visits: replace NaN routing entries before DTMC solve.
        _csr_fill_nan_rows(Pchain)

        # the routing matrix carries a JMT-oriented uniform fill on DISABLED (node,class) pairs;
        # a class with no service at a station cannot be there -- see _kb/06-solver-catalog.md
        served = np.ones(Pchain.shape[0])
        # ABSENT IS THE EMPTY ARRAY HERE, NOT None: every index map on
        # NetworkStruct defaults to np.array([]), so an `is not None` test is
        # always true and the -1 fallback below was unreachable. A struct built
        # without rates has no disabled (station,class) pair to drop.
        if sn.rates is not None and np.size(sn.rates) > 0:
            stf2st = sn.statefulToStation
            have_stf2st = stf2st is not None and np.size(stf2st) > 0
            for ist in range(M):
                sti = int(stf2st[ist]) if (have_stf2st and ist < np.size(stf2st)) else -1
                if sti < 0 or sti >= sn.nstations:
                    continue
                # a Place, and a station declaring server types, carry NaN station rates by construction
                ntype = sn.nodetype[int(sn.stationToNode[sti])]
                if ntype in (NodeType.PLACE, NodeType.TRANSITION):
                    continue
                if _sn_has_server_types(sn, sti):
                    continue
                for ik_idx, ik in enumerate(classes_in_chain):
                    if not np.isnan(sn.rates[sti, int(ik)]):
                        continue
                    idx = ist * nIC + ik_idx
                    if idx < served.shape[0]:
                        served[idx] = 0.0
        if served.size and not served.all():
            D = sp.diags(served)
            Pchain = sp.csr_matrix(D @ Pchain @ D)
            Pchain.eliminate_zeros()

        visited = np.asarray(Pchain.sum(axis=1)).ravel() > 0
        # keep only states a chain job can reach: an unreachable pass-through row whose successor is dropped
        # turns absorbing and steals mass from the real chain (cache hit/miss classes at the delay)
        visited &= _chain_reachable(Pchain, _chain_seeds(sn, classes_in_chain, True),
                                    _retrieval_edges(sn, classes_in_chain, True))

        # see _kb/03-api-layer.md for rationale
        row_sums = np.ones(Pchain.shape[0])
        if any(nt == NodeType.FORK for nt in sn.nodetype):
            row_sums = _csr_normalize_rows(Pchain, FINE_TOL)

        # Solve traffic equations using DTMC
        if np.sum(visited) > 0:
            vidx = np.where(visited)[0]
            Pchain_visited = Pchain[vidx, :][:, vidx]

            # see _kb/03-api-layer.md for rationale
            try:
                alpha_visited = dtmc_solve(Pchain_visited)
            except (ValueError, np.linalg.LinAlgError):  # singular or no recurrent state
                alpha_visited = np.full(Pchain_visited.shape[0], np.nan)
            # Fallback to dtmc_solve_reducible if dtmc_solve fails (e.g., reducible chain)
            if np.all(alpha_visited == 0) or np.any(np.isnan(alpha_visited)):
                try:
                    alpha_visited = dtmc_solve_reducible(Pchain_visited)
                except (ValueError, np.linalg.LinAlgError):
                    alpha_visited = np.zeros(Pchain_visited.shape[0])
        else:
            alpha_visited = np.ones(np.sum(visited)) / np.sum(visited)

        # Expand back to full visited set
        alpha = np.zeros(M * nIC)
        alpha[visited] = alpha_visited

        # see _kb/03-api-layer.md for rationale
        if any(nt == NodeType.FORK for nt in sn.nodetype) and np.any(row_sums > 1 + FINE_TOL):
            for idx in range(len(alpha)):
                if alpha[idx] > FINE_TOL:
                    alpha[idx] = 1

        # Create visit matrix
        visits = np.zeros((M, K))
        for ist in range(M):
            for ik_idx, ik in enumerate(classes_in_chain):
                visits[ist, int(ik)] = alpha[ist * nIC + ik_idx]

        # Normalize at the chain anchor using the stateful mapping, like MATLAB.
        refstat_station = int(refstatchain[c])
        if hasattr(sn, 'stationToStateful') and sn.stationToStateful is not None and refstat_station < len(sn.stationToStateful):
            refstat_idx = int(sn.stationToStateful[refstat_station])
        else:
            refstat_idx = refstat_station
        if refstat_idx < M:
            normSum = np.sum(visits[refstat_idx, classes_in_chain])
            if normSum > FINE_TOL:
                visits = visits / normSum

        # Remove numerical noise
        visits = np.abs(visits)
        sn.visits[c] = visits

        # see _kb/03-api-layer.md for rationale

        if sn.rtnodes is not None:
            # Extract chain-specific node routing matrix
            nodes_cols = np.zeros(N * nIC, dtype=int)
            for ind in range(N):
                for ik_idx, ik in enumerate(classes_in_chain):
                    nodes_cols[ind * nIC + ik_idx] = ind * K + int(ik)

            if np.any(nodes_cols >= sn.rtnodes.shape[1]):
                nodes_cols = nodes_cols[nodes_cols < sn.rtnodes.shape[1]]

            if len(nodes_cols) > 0:
                nodes_Pchain = sp.csr_matrix(rtnodes_sparse[nodes_cols, :][:, nodes_cols])
            else:
                nodes_Pchain = sp.csr_matrix((0, 0))

            # see _kb/03-api-layer.md for rationale
            _csr_fill_nan_rows(nodes_Pchain)

            # THE SAME DISABLED-PAIR MASK THE STATION BLOCK APPLIES ABOVE, and it
            # matters more here: at station level a (station,class) the class
            # cannot be served at is a dead end, while the node kernel keeps the
            # class-switch nodes between the stations, so the disabled states
            # close into a whole spurious CYCLE. A materialised LQN replica is
            # exactly that -- replica 2's stations still carry replica 1's classes
            # in rtnodes -- and dtmc_solve_reducible then splits the mass between
            # the real chain and the phantom one, giving every node of replica 2
            # a visit in replica 1's classes. See _kb/03-api-layer.md.
            nodes_served = np.ones(nodes_Pchain.shape[0])
            if sn.rates is not None and np.size(sn.rates) > 0:
                nd2st = sn.nodeToStation
                have_nd2st = nd2st is not None and np.size(nd2st) > 0
                for ind in range(N):
                    sti = int(nd2st[ind]) if (have_nd2st and ind < np.size(nd2st)) else -1
                    if sti < 0 or sti >= sn.nstations:
                        continue
                    # a Place, and a station declaring server types, carry NaN station rates by construction
                    if sn.nodetype[ind] in (NodeType.PLACE, NodeType.TRANSITION):
                        continue
                    if _sn_has_server_types(sn, sti):
                        continue
                    for ik_idx, ik in enumerate(classes_in_chain):
                        if not np.isnan(sn.rates[sti, int(ik)]):
                            continue
                        idx = ind * nIC + ik_idx
                        if idx < nodes_served.shape[0]:
                            nodes_served[idx] = 0.0
            if nodes_served.size and not nodes_served.all():
                nodes_D = sp.diags(nodes_served)
                nodes_Pchain = sp.csr_matrix(nodes_D @ nodes_Pchain @ nodes_D)
                nodes_Pchain.eliminate_zeros()

            nodes_visited = np.asarray(nodes_Pchain.sum(axis=1)).ravel() > 0
            nodes_visited &= _chain_reachable(nodes_Pchain, _chain_seeds(sn, classes_in_chain, False),
                                              _retrieval_edges(sn, classes_in_chain, False))

            # Normalize for Fork nodes
            # Record original row sums to correct visit ratios after DTMC solve.
            nodes_row_sums = np.ones(nodes_Pchain.shape[0])
            if any(nt == NodeType.FORK for nt in sn.nodetype):
                nodes_row_sums = _csr_normalize_rows(nodes_Pchain, FINE_TOL)

            # Solve traffic equations
            if np.sum(nodes_visited) > 0:
                nvidx = np.where(nodes_visited)[0]
                nodes_Pchain_visited = nodes_Pchain[nvidx, :][:, nvidx]

                # see _kb/03-api-layer.md for rationale
                try:
                    nodes_alpha_visited = dtmc_solve(nodes_Pchain_visited)
                except (ValueError, np.linalg.LinAlgError):  # singular or no recurrent state
                    nodes_alpha_visited = np.full(nodes_Pchain_visited.shape[0], np.nan)
                # Fallback to dtmc_solve_reducible if dtmc_solve fails (e.g., reducible chain)
                if np.all(nodes_alpha_visited == 0) or np.any(np.isnan(nodes_alpha_visited)):
                    try:
                        nodes_alpha_visited = dtmc_solve_reducible(nodes_Pchain_visited)
                    except (ValueError, np.linalg.LinAlgError):
                        nodes_alpha_visited = np.zeros(nodes_Pchain_visited.shape[0])
            else:
                nodes_alpha_visited = np.ones(np.sum(nodes_visited)) / np.sum(nodes_visited)

            # Expand back to full visited set
            nodes_alpha = np.zeros(N * nIC)
            nodes_alpha[nodes_visited] = nodes_alpha_visited

            # SPN-based fork correction for node visits: stations/Fork get visit=1,
            # Join nodes get visit = number of direct predecessors.
            if any(nt == NodeType.FORK for nt in sn.nodetype) and np.any(nodes_row_sums > 1 + FINE_TOL):
                for idx in range(len(nodes_alpha)):
                    if nodes_alpha[idx] > FINE_TOL:
                        nd = idx // nIC
                        if nd < len(sn.nodetype) and sn.nodetype[nd] == NodeType.JOIN:
                            r = int(classes_in_chain[idx % nIC])
                            col = nd * K + r
                            n_sources = int(np.sum(sn.rtnodes[:, col] > FINE_TOL))
                            nodes_alpha[idx] = n_sources
                        else:
                            nodes_alpha[idx] = 1

            # Create nodevisits matrix
            nodevisits = np.zeros((N, K))
            for ind in range(N):
                for ik_idx, ik in enumerate(classes_in_chain):
                    nodevisits[ind, int(ik)] = nodes_alpha[ind * nIC + ik_idx]

            # Normalize at the chain anchor's node
            if hasattr(sn, 'statefulToNode') and sn.statefulToNode is not None:
                refstat_idx = int(refstatchain[c])
                refnode_idx = int(sn.stationToNode[refstat_idx])  # refstat is a STATION index
                nodeNormSum = np.sum(nodevisits[refnode_idx, classes_in_chain])
                if nodeNormSum > FINE_TOL:
                    nodevisits = nodevisits / nodeNormSum

            # Clean up numerical noise
            nodevisits[nodevisits < 0] = 0
            nodevisits = np.nan_to_num(nodevisits, nan=0.0)
            sn.nodevisits[c] = nodevisits


# ============================================================================
# Fork/Join functions
# ============================================================================

def sn_set_fork_fanout(
    sn: NetworkStruct,
    fork_node_idx: int,
    fan_out: int
) -> NetworkStruct:
    """
    Set fork fanout (tasksPerLink) for a Fork node.

    Updates the fanOut field in nodeparam for a Fork node.

    Args:
        sn: NetworkStruct object
        fork_node_idx: Node index of the Fork node (0-based)
        fan_out: Number of tasks per output link (>= 1)

    Returns:
        Modified NetworkStruct

    Raises:
        ValueError: If the specified node is not a Fork node

    References:
        MATLAB: matlab/src/api/sn/sn_set_fork_fanout.m
    """
    # Verify it's a Fork node
    if sn.nodetype[fork_node_idx] != NodeType.FORK:
        raise ValueError(f'sn_set_fork_fanout: Node {fork_node_idx} is not a Fork node')

    # Initialize nodeparam if needed
    if sn.nodeparam is None:
        sn.nodeparam = [None] * sn.nnodes

    if sn.nodeparam[fork_node_idx] is None:
        sn.nodeparam[fork_node_idx] = {}

    # Update nodeparam
    sn.nodeparam[fork_node_idx]['fanOut'] = fan_out

    return sn


# ============================================================================
# Batch update functions
# ============================================================================

def sn_set_service_batch(
    sn: NetworkStruct,
    rates: np.ndarray,
    scvs: Optional[np.ndarray] = None,
    auto_refresh: bool = False
) -> NetworkStruct:
    """
    Set service rates for multiple station-class pairs.

    Batch update of service rates. NaN values are skipped (not updated).
    More efficient than calling sn_set_service multiple times.

    Args:
        sn: NetworkStruct object
        rates: Matrix of new rates (nstations x nclasses), NaN = skip
        scvs: Matrix of new SCVs (optional)
        auto_refresh: If True, refresh process fields (default False)

    Returns:
        Modified NetworkStruct

    References:
        MATLAB: matlab/src/api/sn/sn_set_service_batch.m
    """
    from .utils import sn_refresh_process_fields

    M = sn.nstations
    K = sn.nclasses

    rates = np.asarray(rates)

    # Track updated pairs for auto-refresh
    updated_pairs = []

    # Update rates
    for i in range(min(M, rates.shape[0])):
        for j in range(min(K, rates.shape[1])):
            if not np.isnan(rates[i, j]):
                if sn.rates is None:
                    sn.rates = np.zeros((M, K))
                sn.rates[i, j] = rates[i, j]
                updated_pairs.append((i, j))

    # Update SCVs if provided
    if scvs is not None:
        scvs = np.asarray(scvs)
        for i in range(min(M, scvs.shape[0])):
            for j in range(min(K, scvs.shape[1])):
                if not np.isnan(scvs[i, j]):
                    if sn.scv is None:
                        sn.scv = np.ones((M, K))
                    sn.scv[i, j] = scvs[i, j]

    # Auto-refresh if requested
    if auto_refresh:
        for ist, r in updated_pairs:
            sn = sn_refresh_process_fields(sn, ist, r)

    return sn


def sn_schedule_nominal(sn: NetworkStruct, ist: int, r: int):
    """
    Width-weighted time-average (D0bar, D1bar) of a MAPt or PHt slot of sn.proc.

    The slot of a time-varying process holds a schedule rather than a single
    (D0, D1) pair. MATLAB stores it as {breakpoints, A, B, cyclic[, segMark[,
    segBatch]]}; the Python struct stores the same content flat as
    [breakpoints, A_1..A_n, B_1..B_n, cyclic] (no marks/batches). For MAPt the
    pairs are (D0_k, D1_k); for PHt they are (alpha_k, S_k) and the equivalent
    MAP pair is (S_k, -S_k*1*alpha_k).

    Args:
        sn: NetworkStruct object
        ist: Station index (0-based)
        r: Class index (0-based)

    Returns:
        Tuple (D0bar, D1bar, breakpoints, segD0, segD1, cyclic, segMark, segBatch)
        with segD0/segD1 the per-segment MAP pairs and segMark/segBatch the
        per-segment mark and batch structures ([] when the slot has none).

    References:
        MATLAB: matlab/src/api/sn/sn_schedule_nominal.m
    """
    from ...constants import ProcessType

    slot = sn.proc[ist][r]
    if slot is None or len(slot) < 4:
        raise ValueError('sn_schedule_nominal: a MAPt/PHt slot of sn.proc must hold {breakpoints, A, B, cyclic}')

    seg_mark = []
    seg_batch = []
    if len(slot) == 4 and isinstance(slot[1], (list, tuple)) and isinstance(slot[2], (list, tuple)) \
            and not isinstance(slot[1], np.ndarray):
        # nested layout {breakpoints, {A_k}, {B_k}, cyclic}
        first = [np.atleast_2d(np.asarray(a, dtype=float)) for a in slot[1]]
        second = [np.atleast_2d(np.asarray(b, dtype=float)) for b in slot[2]]
        cyclic = bool(slot[3])
    elif len(slot) >= 5 and isinstance(slot[1], (list, tuple)) and not isinstance(slot[1], np.ndarray):
        first = [np.atleast_2d(np.asarray(a, dtype=float)) for a in slot[1]]
        second = [np.atleast_2d(np.asarray(b, dtype=float)) for b in slot[2]]
        cyclic = bool(slot[3])
        seg_mark = list(slot[4]) if slot[4] is not None else []
        if len(slot) >= 6 and slot[5] is not None:
            seg_batch = list(slot[5])
    else:
        # flat layout [breakpoints, A_1..A_n, B_1..B_n, cyclic]
        n = (len(slot) - 2) // 2
        first = [np.atleast_2d(np.asarray(slot[1 + k], dtype=float)) for k in range(n)]
        second = [np.atleast_2d(np.asarray(slot[1 + n + k], dtype=float)) for k in range(n)]
        cyclic = bool(slot[-1])
    breakpoints = np.asarray(slot[0], dtype=float).ravel()
    n = len(first)

    procid = sn.procid[ist, r] if sn.procid is not None else None
    procid_val = getattr(procid, 'value', procid)
    is_mapt = procid_val != ProcessType.PHT.value

    seg_d0 = []
    seg_d1 = []
    for k in range(n):
        if is_mapt:
            seg_d0.append(first[k])
            seg_d1.append(second[k])
        else:
            Sm = second[k]
            alpha = np.asarray(first[k], dtype=float).reshape(1, -1)
            seg_d0.append(Sm)
            seg_d1.append((-np.sum(Sm, axis=1)).reshape(-1, 1) @ alpha)

    widths = np.diff(breakpoints)
    total = float(np.sum(widths))
    D0bar = np.zeros_like(seg_d0[0])
    D1bar = np.zeros_like(seg_d1[0])
    for k in range(n):
        D0bar = D0bar + (widths[k] / total) * seg_d0[k]
        D1bar = D1bar + (widths[k] / total) * seg_d1[k]

    return D0bar, D1bar, breakpoints, seg_d0, seg_d1, cyclic, seg_mark, seg_batch


# ============================================================================
# Non-Markovian to PH conversion
# ============================================================================

def sn_nonmarkov_toph(
    sn: NetworkStruct,
    options: Optional[Dict[str, Any]] = None
) -> NetworkStruct:
    """
    Convert non-Markovian distributions to Phase-Type using approximation.

    Scans all service and arrival processes in the network
    structure and converts non-Markovian distributions to Markovian Arrival
    Processes (MAPs) using the specified approximation method.

    Supported non-Markovian distributions:
    - GAMMA: Gamma distribution
    - WEIBULL: Weibull distribution
    - LOGNORMAL: Lognormal distribution
    - LOGLOGISTIC: Log-logistic distribution
    - MASSATORIGIN: atom at zero mixed with a law (two-moment APH fit)
    - PARETO: Pareto distribution
    - UNIFORM: Uniform distribution
    - DET: Deterministic (converted to Erlang)

    Args:
        sn: NetworkStruct object (from getStruct())
        options: Solver options dict with fields:
            - config.nonmkv: Method for conversion ('none', 'bernstein')
            - config.nonmkvorder: Number of phases for approximation (default 20)
            - config.preserveDet: Keep deterministic distributions (for MAP/D/c)

    Returns:
        Modified NetworkStruct with converted processes

    References:
        MATLAB: matlab/src/api/sn/sn_nonmarkov_toph.m
    """
    from ...constants import ProcessType
    from ..mam import map_bernstein, map_scale, map_erlang, map_pie, map_mean
    import warnings
    from scipy import stats

    if options is None:
        options = {}

    # Get non-Markovian conversion method from options
    config = options.get('config', {})
    nonmkv_method = config.get('nonmkv', 'bernstein')

    # If method is 'none', return without any conversion
    if nonmkv_method.lower() == 'none':
        return sn

    # Get number of phases from options (default 20)
    n_phases = config.get('nonmkvorder', 20)
    # Family used when a concrete distribution has to be replaced by a Markovian
    # surrogate: 'cme' fits a concentrated matrix exponential plus an exponential
    # tail, 'ph' keeps the Erlang. At a budget of n_phases the ME reaches an SCV
    # of O(1/n_phases^2) where the Erlang stops at 1/n_phases, so 'cme' is the
    # default; SSA, Fluid and JMT pass 'ph' because they cannot consume an ME.
    phfit = str(config.get('phfit', 'cme')).lower()

    # Check if we should preserve deterministic distributions
    preserve_det = config.get('preserveDet', False)

    # Markovian ProcessType IDs (no conversion needed)
    markovian_types = {
        ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP,
        ProcessType.PH, ProcessType.APH, ProcessType.MAP, ProcessType.DMAP,
        ProcessType.MMAP, ProcessType.MPH, ProcessType.MMAPT, ProcessType.MPHT,
        # A BMAP is Markovian (batch blocks over one modulating chain); refitting
        # it to a PH collapsed every batch to one job.
        ProcessType.BMAP,
        # see _kb/03-api-layer.md for rationale
        ProcessType.ME, ProcessType.RAP,
        ProcessType.COXIAN, ProcessType.COX2, ProcessType.MMPP2,
        ProcessType.IMMEDIATE, ProcessType.DISABLED,
        # see _kb/03-api-layer.md for rationale
        ProcessType.NHPP, ProcessType.NNPP,
        ProcessType.MAPT, ProcessType.PHT
    }

    M = sn.nstations
    K = sn.nclasses

    # MATLAB passes sn by value. Callers hand in the model's cached struct, so
    # converting in place leaked the PH surrogate into the next solver built on
    # the same model (an SSA after a CTMC read half-converted fields).
    import copy
    sn_copied = False

    for ist in range(M):
        for r in range(K):
            # Get process type
            if sn.procid is None or ist >= sn.procid.shape[0] or r >= sn.procid.shape[1]:
                continue

            proc_type_val = sn.procid[ist, r]

            # Skip if procType is NaN
            if proc_type_val is None or (isinstance(proc_type_val, float) and np.isnan(proc_type_val)):
                continue

            # Convert to ProcessType enum if needed
            if isinstance(proc_type_val, ProcessType):
                proc_type = proc_type_val
            elif isinstance(proc_type_val, (int, float)):
                proc_type_list = list(ProcessType)
                idx = int(proc_type_val)
                if 0 <= idx < len(proc_type_list):
                    proc_type = proc_type_list[idx]
                else:
                    continue
            else:
                continue

            # Skip if already Markovian, disabled, or immediate
            if proc_type in markovian_types:
                continue

            # Get target mean from rates
            if sn.rates is None or ist >= sn.rates.shape[0] or r >= sn.rates.shape[1]:
                continue
            rate = sn.rates[ist, r]
            if rate <= 0 or np.isnan(rate) or np.isinf(rate):
                continue
            target_mean = 1.0 / rate

            # Check if we should skip Det conversion for exact MAP/D/c analysis
            if proc_type == ProcessType.DET and preserve_det:
                continue

            if not sn_copied:
                sn = copy.deepcopy(sn)
                sn_copied = True

            # Issue warning
            warnings.warn(
                f'Distribution {proc_type.name} at station {ist} class {r} is '
                f'non-Markovian and will be converted to PH ({n_phases} phases).',
                UserWarning
            )

            # Get original process parameters
            orig_proc = None
            if sn.proc is not None and ist < len(sn.proc) and sn.proc[ist] is not None:
                if r < len(sn.proc[ist]):
                    orig_proc = sn.proc[ist][r]

            # Define PDF function based on distribution type
            pdf_func = None

            # Set only by the families with a closed-form tail, and read only by
            # the long-tail fit below.
            ccdf_func = None

            if proc_type == ProcessType.GAMMA:
                if orig_proc is not None and len(orig_proc) >= 2:
                    shape = orig_proc[0]
                    scale = orig_proc[1]
                    pdf_func = lambda x, s=shape, sc=scale: stats.gamma.pdf(x, a=s, scale=sc)
                    ccdf_func = lambda x, s=shape, sc=scale: float(stats.gamma.sf(x, a=s, scale=sc))

            elif proc_type == ProcessType.WEIBULL:
                if orig_proc is not None and len(orig_proc) >= 2:
                    shape_param = orig_proc[0]  # r
                    scale_param = orig_proc[1]  # alpha
                    pdf_func = lambda x, c=shape_param, sc=scale_param: stats.weibull_min.pdf(x, c=c, scale=sc)
                    ccdf_func = lambda x, c=shape_param, sc=scale_param: float(stats.weibull_min.sf(x, c=c, scale=sc))

            elif proc_type == ProcessType.LOGNORMAL:
                if orig_proc is not None and len(orig_proc) >= 2:
                    mu = orig_proc[0]
                    sigma = orig_proc[1]
                    pdf_func = lambda x, m=mu, s=sigma: stats.lognorm.pdf(x, s=s, scale=np.exp(m))
                    ccdf_func = lambda x, m=mu, s=sigma: float(stats.lognorm.sf(x, s=s, scale=np.exp(m)))

            elif proc_type == ProcessType.LOGLOGISTIC:
                # Stored order matches LogLogistic.getProcess: [beta, alpha]
                if orig_proc is not None and len(orig_proc) >= 2:
                    beta_ll = float(orig_proc[0])
                    alpha_ll = float(orig_proc[1])
                    pdf_func = lambda x, b=beta_ll, a=alpha_ll: stats.fisk.pdf(x, c=b, scale=a)
                    ccdf_func = lambda x, b=beta_ll, a=alpha_ll: float(stats.fisk.sf(x, c=b, scale=a))
                # The power-law tail defeats the Bernstein fit, which truncates
                # the support and undershoots the Pollaczek-Khinchine mean (as
                # MATLAB): a finite SCV >= 1 goes to a two-moment APH, an
                # infinite SCV (beta <= 2) to the long-tail ccdf fit.
                scv_ll = float(sn.scv[ist, r]) if sn.scv is not None else float('nan')
                if phfit != 'hyperexp' and np.isfinite(target_mean) and target_mean > 0:
                    if np.isfinite(scv_ll) and scv_ll >= 1:
                        from ...distributions.markovian import APH as _APH
                        fitted = _APH.fit_mean_and_scv(target_mean, scv_ll)
                        MAP = (fitted.getD0(), fitted.getD1())
                        sn = _update_sn_for_map(sn, ist, r, MAP, MAP[0].shape[0])
                        continue
                    elif np.isinf(scv_ll) and ccdf_func is not None:
                        MAP_lt, n_lt = _fit_long_tail_surrogate(ccdf_func, target_mean)
                        if MAP_lt is not None:
                            sn = _update_sn_for_map(sn, ist, r, MAP_lt, n_lt)
                            continue

            elif proc_type == ProcessType.MASSATORIGIN:
                # An atom at zero has no density for the Bernstein fit to read,
                # and its SCV is above one whenever the inner law is not too
                # concentrated, where the generic Erlang cannot follow. A
                # two-moment APH matches mean and SCV exactly, so it reproduces
                # the Pollaczek-Khinchine mean that MVA and MAM use (as MATLAB).
                from ...distributions.markovian import APH as _APH
                target_scv_m = float(sn.scv[ist, r]) if sn.scv is not None else 1.0
                fitted = _APH.fit_mean_and_scv(target_mean, target_scv_m)
                MAP = (fitted.getD0(), fitted.getD1())
                sn = _update_sn_for_map(sn, ist, r, MAP, MAP[0].shape[0])
                continue

            elif proc_type == ProcessType.PARETO:
                if orig_proc is not None and len(orig_proc) >= 2:
                    shape_param = orig_proc[0]  # alpha
                    scale_param = orig_proc[1]  # k (minimum value)
                    pdf_func = lambda x, a=shape_param, sc=scale_param: stats.pareto.pdf(x, b=a, scale=sc)
                    ccdf_func = lambda x, a=shape_param, sc=scale_param: float(stats.pareto.sf(x, b=a, scale=sc))

            elif proc_type == ProcessType.UNIFORM:
                if orig_proc is not None and len(orig_proc) >= 2:
                    min_val = orig_proc[0]
                    max_val = orig_proc[1]
                    pdf_func = lambda x, lo=min_val, hi=max_val: stats.uniform.pdf(x, loc=lo, scale=hi-lo)

            elif proc_type == ProcessType.DET:
                # Deterministic: ERLANG ONLY, never the CME fitter, whatever
                # phfit asks for (as MATLAB sn_nonmarkov_toph). A concentrated
                # ME matches the first two moments far better but is not a
                # Markovian generator, so a CTMC built from it does not describe
                # the model.
                MAP = map_erlang(target_mean, n_phases)
                sn = _update_sn_for_map(sn, ist, r, MAP, n_phases)
                continue

            # A concentrated ME matching the first two moments EXACTLY reproduces
            # the Pollaczek-Khinchine mean, which the Bernstein fit does not: on
            # M/Gamma/1 at rho 0.5 the shape fit lands 2.7e-2 away from the exact
            # mean queue length while the two-moment ME lands on it. The Bernstein
            # path is kept for phfit='ph', where it carries shape information that
            # a two-moment fit cannot, and for the solvers that need a phase-type.
            # The long-tail fit, when it was asked for and the law has a tail to
            # fit. It matches the ccdf at points spread over decades rather than
            # matching two moments, so it is the route for a Pareto, a Weibull
            # with shape below one or a Lognormal with a large sigma; a
            # light-tailed law has nothing for it to do and falls through to the
            # fits below.
            if phfit == 'hyperexp' and ccdf_func is not None:
                MAP_lt, n_lt = _fit_long_tail_surrogate(ccdf_func, target_mean)
                if MAP_lt is not None:
                    sn = _update_sn_for_map(sn, ist, r, MAP_lt, n_lt)
                    continue

            target_scv = float(sn.scv[ist, r]) if sn.scv is not None else 1.0
            if phfit == 'cme' and 0.0 <= target_scv < 1.0:
                MAP, actual_me = _fit_concentrated_surrogate(
                    target_mean, target_scv, n_phases, phfit)
                sn = _update_sn_for_map(sn, ist, r, MAP, actual_me)
                continue

            # Apply Bernstein approximation if PDF function is defined
            if pdf_func is not None:
                MAP = map_bernstein(pdf_func, n_phases)
                # Rescale to the target mean: map_scale multiplies the rates
                # by factor, dividing the mean by factor.
                cur_mean = map_mean(MAP[0], MAP[1])
                MAP = map_scale(MAP[0], MAP[1], target_mean)
            else:
                # Generic fallback: same concentrated surrogate as the Det branch,
                # targeting the SCV recorded in sn.
                target_scv = float(sn.scv[ist, r]) if sn.scv is not None else 0.0
                MAP, _ = _fit_concentrated_surrogate(target_mean, target_scv, n_phases, phfit)

            # Update the network structure for the converted MAP
            actual_phases = MAP[0].shape[0] if isinstance(MAP, (list, tuple)) else n_phases
            sn = _update_sn_for_map(sn, ist, r, MAP, actual_phases)

    # see _kb/03-api-layer.md for rationale
    if hasattr(sn, 'nodeparam') and sn.nodeparam:
        from ...lang.base import NodeType as _NodeType
        transition_v = int(_NodeType.TRANSITION.value) if hasattr(_NodeType.TRANSITION, 'value') else int(_NodeType.TRANSITION)
        for ind, nparam in sn.nodeparam.items():
            if not hasattr(sn, 'nodetype') or sn.nodetype is None or ind >= len(sn.nodetype):
                continue
            nt = sn.nodetype[ind]
            nt_val = int(nt.value) if hasattr(nt, 'value') else int(nt)
            if nt_val != transition_v:
                continue
            nmodes = int(getattr(nparam, 'nmodes', 0) if not isinstance(nparam, dict) else nparam.get('nmodes', 0))
            if nmodes <= 0:
                continue

            distributions = getattr(nparam, 'distributions', None) if not isinstance(nparam, dict) else nparam.get('distributions', None)
            firingproc = getattr(nparam, 'firingproc', None) if not isinstance(nparam, dict) else nparam.get('firingproc', None)
            firingpie = getattr(nparam, 'firingpie', None) if not isinstance(nparam, dict) else nparam.get('firingpie', None)
            firingphases = getattr(nparam, 'firingphases', None) if not isinstance(nparam, dict) else nparam.get('firingphases', None)
            firingprocid = getattr(nparam, 'firingprocid', None) if not isinstance(nparam, dict) else nparam.get('firingprocid', None)
            if distributions is None or firingproc is None:
                continue

            for m in range(nmodes):
                dist = distributions[m] if m < len(distributions) else None
                if dist is None:
                    continue
                # Skip if already PH (Markovian path populated firingproc).
                already_ph = (firingproc[m] is not None) and (firingphases is not None and m < len(firingphases) and not np.isnan(float(firingphases[m])))
                if already_ph:
                    continue

                # Resolve target mean.
                try:
                    target_mean = float(dist.getMean())
                except (TypeError, ValueError, NotImplementedError):  # no mean: handled as undefined below
                    target_mean = float('nan')

                # Identify class name for warning + DET branch.
                class_name = type(dist).__name__

                if class_name == 'Det':
                    if preserve_det:
                        continue
                    MAP = map_erlang(target_mean, n_phases)
                elif not np.isfinite(target_mean) or target_mean <= 0:
                    # Undefined mean (e.g. Pareto with shape <= 1): unit-mean Erlang
                    MAP = map_erlang(1.0, n_phases)
                else:
                    # Generic continuous distribution: Bernstein fit of the PDF,
                    # rescaled to the target mean; Erlang fallback on failure
                    if hasattr(dist, 'evalPDF'):
                        try:
                            pdf_func = lambda x, _d=dist: float(_d.evalPDF(x))
                            MAP = map_bernstein(pdf_func, n_phases)
                            MAP = map_scale(MAP[0], MAP[1], target_mean)
                        except (NotImplementedError, TypeError, ValueError):  # no usable PDF: Erlang fallback
                            MAP = map_erlang(target_mean, n_phases)
                    else:
                        MAP = map_erlang(target_mean, n_phases)

                D0 = np.atleast_2d(np.asarray(MAP[0], dtype=float))
                D1 = np.atleast_2d(np.asarray(MAP[1], dtype=float))
                actual_phases = int(D0.shape[0])
                try:
                    pie = np.atleast_1d(np.asarray(map_pie(MAP), dtype=float)).ravel()
                except (ValueError, np.linalg.LinAlgError):  # singular embedded chain: start in phase 1
                    pie = np.zeros(actual_phases, dtype=float)
                    if actual_phases > 0:
                        pie[0] = 1.0
                if pie.size < actual_phases:
                    pie = np.pad(pie, (0, actual_phases - pie.size))

                warnings.warn(
                    f'Firing distribution {class_name} at Transition node {ind} mode {m} is '
                    f'non-Markovian and will be converted to PH ({actual_phases} phases).',
                    UserWarning
                )

                firingproc[m] = (D0, D1)
                firingpie[m] = pie
                firingphases[m] = float(actual_phases)
                if firingprocid is not None and m < len(firingprocid):
                    firingprocid[m] = int(ProcessType.MAP.value) if hasattr(ProcessType.MAP, 'value') else int(ProcessType.MAP)

    return sn



def sn_nonmarkov_refuse_unconverted(sn: NetworkStruct, caller: str = 'SolverCTMC') -> None:
    """Refuse a law that config.nonmkv='none' left without a phase-type representation.

    sn_nonmarkov_toph returns early under 'none', so a Gamma, Weibull, Det, ... keeps its raw parameters and a
    CTMC has no phases to enumerate for it. The law is refused by its FeatureSet name (LINE:unsupported:Gamma,
    ...), as MATLAB ctmc_refuse_nonmarkov, the JAR SnNonmarkovToPh.refuseUnconverted and C++ do.
    """
    from ...constants import ProcessType
    from ..io.errors import LineUnsupportedError
    markovian = {
        ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP,
        ProcessType.PH, ProcessType.APH, ProcessType.MAP, ProcessType.DMAP,
        ProcessType.MMAP, ProcessType.MPH, ProcessType.MMAPT, ProcessType.MPHT,
        ProcessType.ME, ProcessType.RAP,
        ProcessType.COXIAN, ProcessType.COX2, ProcessType.MMPP2,
        ProcessType.IMMEDIATE, ProcessType.DISABLED,
        ProcessType.NHPP, ProcessType.NNPP, ProcessType.MAPT, ProcessType.PHT,
    }
    multiword = {'DISCRETEUNIFORM': 'DiscreteUniform'}
    tail = (" without a phase-type representation, which a CTMC cannot carry; use nonmkv='bernstein' "
            "or declare a phase-type law.")
    procid = getattr(sn, 'procid', None)
    if procid is not None:
        members = {m.value for m in ProcessType}
        for ist in range(min(sn.nstations, procid.shape[0])):
            for r in range(min(sn.nclasses, procid.shape[1])):
                v = procid[ist, r]
                if isinstance(v, ProcessType):
                    pt = v
                elif isinstance(v, (int, float, np.integer, np.floating)) and not np.isnan(v) and int(v) in members:
                    pt = ProcessType(int(v))  # by value: the Python enum starts at EXP=1, not at list position 0
                else:
                    continue
                if pt in markovian or ProcessType.isMarkedSchedule(pt):
                    continue
                nm = multiword.get(pt.name, pt.name.capitalize())
                station = sn.nodenames[int(sn.stationToNode[ist])]
                raise LineUnsupportedError("%s: config.nonmkv='none' leaves the %s service of class '%s' at station "
                                           "'%s'%s" % (caller, nm, sn.classnames[r], station, tail),
                                           error_id='LINE:unsupported:%s' % nm)
    nodeparam = getattr(sn, 'nodeparam', None)
    if not isinstance(nodeparam, dict):
        return
    transition_v = int(NodeType.TRANSITION.value) if hasattr(NodeType.TRANSITION, 'value') else int(NodeType.TRANSITION)
    for ind, nparam in nodeparam.items():
        if sn.nodetype is None or ind >= len(sn.nodetype):
            continue
        nt = sn.nodetype[ind]
        if (int(nt.value) if hasattr(nt, 'value') else int(nt)) != transition_v:
            continue
        get = (lambda k: nparam.get(k, None)) if isinstance(nparam, dict) else (lambda k: getattr(nparam, k, None))
        distributions, firingproc, firingphases = get('distributions'), get('firingproc'), get('firingphases')
        if distributions is None or firingproc is None:
            continue
        for m in range(int(get('nmodes') or 0)):
            dist = distributions[m] if m < len(distributions) else None
            if dist is None:
                continue
            if firingproc[m] is not None and firingphases is not None and m < len(firingphases) \
                    and not np.isnan(float(firingphases[m])):
                continue
            nm = type(dist).__name__
            raise LineUnsupportedError("%s: config.nonmkv='none' leaves the %s firing law of mode %d of transition "
                                       "'%s'%s" % (caller, nm, m + 1, sn.nodenames[ind], tail),
                                       error_id='LINE:unsupported:%s' % nm)


def _fit_long_tail_surrogate(ccdf_func, target_mean):
    """
    A hyperexponential fitted to the ccdf across decades (Feldmann and Whitt
    1998), returned as its MAP pair and rescaled to the mean the struct carries.

    ``(None, 0)`` when the recursion declines the law: the components have to
    dominate one another at their own time scales, which a light-tailed law does
    not provide, and answering with a fit that does not hold is worse than
    falling through to the two-moment surrogate.
    """
    from ..mam.hyperexp_longtail import hyperexp_fit_longtail
    from ..mam import map_scale
    try:
        fit = hyperexp_fit_longtail(ccdf_func)
    except ValueError:  # the recursion declines this law
        return None, 0
    p = np.asarray(fit['p'], dtype=float).ravel()
    lam = np.asarray(fit['lambda'], dtype=float).ravel()
    if p.size == 0 or not np.all(np.isfinite(lam)) or np.any(lam <= 0):
        return None, 0
    n = p.size
    D0 = -np.diag(lam)
    D1 = np.diag(lam) @ np.tile(p, (n, 1))
    MAP = map_scale(D0, D1, target_mean)
    return MAP, n


def _fit_concentrated_surrogate(target_mean, target_scv, n_phases, phfit):
    """Build the Markovian surrogate of a concrete distribution.

    With ``phfit='cme'`` the surrogate is a concentrated matrix exponential
    convolved with an exponential (see fit_me_mean_scv): under a budget of
    ``n_phases`` it reaches an SCV of O(1/n_phases^2), where an Erlang of the same
    order stops at 1/n_phases. With ``phfit='ph'`` the Erlang is kept, which is
    what SSA, Fluid and JMT need since they cannot consume a matrix exponential.

    Returns the (D0, D1) pair and its actual number of phases.
    """
    from ..mam import map_erlang

    if phfit == 'cme':
        from ...distributions.markovian import fit_me_mean_scv
        # A Det has SCV 0, which no ME attains; the budget-limited branch of the
        # fitter then returns the most concentrated member that fits.
        scv = max(float(target_scv), 1e-12)
        if scv < 1.0:
            fitted = fit_me_mean_scv(target_mean, min(scv, 1.0 - 1e-12), max_phases=n_phases)
            proc = fitted.getProcess()
            return (proc[0], proc[1]), fitted.getNumberOfPhases()

    MAP = map_erlang(target_mean, n_phases)
    return MAP, n_phases


def _update_sn_for_map(
    sn: NetworkStruct,
    ist: int,
    r: int,
    MAP: Tuple[np.ndarray, np.ndarray],
    n_phases: int
) -> NetworkStruct:
    """
    Update all network structure fields for converted MAP.

    Updates proc, procid, phases, phasessz, phaseshift, mu, phi, pie, nvars, state.

    Args:
        sn: NetworkStruct object
        ist: Station index
        r: Class index
        MAP: MAP representation (D0, D1)
        n_phases: Number of phases

    Returns:
        Modified NetworkStruct

    References:
        MATLAB: matlab/src/api/sn/sn_nonmarkov_toph.m (updateSnForMAP helper)
    """
    from ...constants import ProcessType
    from ..mam import map_pie

    # Save old phasessz before updating (needed for state expansion)
    old_phases = 1
    if sn.phasessz is not None and ist < sn.phasessz.shape[0] and r < sn.phasessz.shape[1]:
        old_phases = int(sn.phasessz[ist, r])

    # Update process representation
    if sn.proc is None:
        sn.proc = [[None] * sn.nclasses for _ in range(sn.nstations)]
    while len(sn.proc) <= ist:
        sn.proc.append([None] * sn.nclasses)
    while len(sn.proc[ist]) <= r:
        sn.proc[ist].append(None)
    sn.proc[ist][r] = MAP

    # Update procid
    if sn.procid is None:
        sn.procid = np.zeros((sn.nstations, sn.nclasses), dtype=object)
    # The conversion methods (map_bernstein, map_erlang, the CME fit) always
    # produce a RENEWAL process, so it is tagged PH, not MAP, exactly as MATLAB
    # updateSnForMAP does. Tagging MAP made the MAM handler treat the service as
    # a correlated arrival process and fall back to the exponential rate: an
    # M/Gamma/1 at rho 0.5 returned the M/M/1 answer 1.0 instead of 0.8125.
    # A surrogate that is NOT a phase-type is tagged ME and recorded in sn.isph,
    # so the CTMC assembles a rational generator and the PH-only consumers refuse.
    from .utils import sn_is_phasetype
    is_ph = sn_is_phasetype(MAP)
    sn.procid[ist, r] = ProcessType.PH if is_ph else ProcessType.ME
    if sn.isph is None:
        sn.isph = np.ones((sn.nstations, sn.nclasses), dtype=bool)
    sn.isph[ist, r] = is_ph

    # Update phases
    if sn.phases is None:
        sn.phases = np.ones((sn.nstations, sn.nclasses))
    sn.phases[ist, r] = n_phases

    # Update phasessz (integer dtype: state-space slicing indexes with these)
    if sn.phasessz is None:
        sn.phasessz = np.ones((sn.nstations, sn.nclasses), dtype=int)
    elif not np.issubdtype(sn.phasessz.dtype, np.integer):
        sn.phasessz = sn.phasessz.astype(int)
    sn.phasessz[ist, r] = max(int(n_phases), 1)

    # Recompute phaseshift for this station (cumulative sum across classes)
    if sn.phaseshift is None:
        sn.phaseshift = np.zeros((sn.nstations, sn.nclasses + 1), dtype=int)
    elif not np.issubdtype(sn.phaseshift.dtype, np.integer):
        sn.phaseshift = sn.phaseshift.astype(int)
    sn.phaseshift[ist, :] = np.concatenate([[0], np.cumsum(sn.phasessz[ist, :])])

    # Update mu (rates from -diag(D0))
    D0 = MAP[0]
    D1 = MAP[1]
    if sn.mu is None:
        sn.mu = [[None] * sn.nclasses for _ in range(sn.nstations)]
    while len(sn.mu) <= ist:
        sn.mu.append([None] * sn.nclasses)
    while len(sn.mu[ist]) <= r:
        sn.mu[ist].append(None)
    sn.mu[ist][r] = -np.diag(D0)

    # Update phi (completion probabilities: sum(D1,2) / -diag(D0))
    D0_diag = -np.diag(D0)
    D1_rowsum = np.sum(D1, axis=1)
    if sn.phi is None:
        sn.phi = [[None] * sn.nclasses for _ in range(sn.nstations)]
    while len(sn.phi) <= ist:
        sn.phi.append([None] * sn.nclasses)
    while len(sn.phi[ist]) <= r:
        sn.phi[ist].append(None)
    with np.errstate(divide='ignore', invalid='ignore'):
        phi_val = D1_rowsum / D0_diag
    sn.phi[ist][r] = phi_val

    # Update pie (initial phase distribution)
    if sn.pie is None:
        sn.pie = [[None] * sn.nclasses for _ in range(sn.nstations)]
    while len(sn.pie) <= ist:
        sn.pie.append([None] * sn.nclasses)
    while len(sn.pie[ist]) <= r:
        sn.pie[ist].append(None)
    sn.pie[ist][r] = map_pie(MAP)

    # Widen the state (and state space) of the station by the new phases, and
    # register the PHASE/LOCAL synchronization of the converted process
    ind = int(sn.stationToNode[ist])
    sched_ist = sn.sched.get(ist) if isinstance(sn.sched, dict) else (sn.sched[ist] if sn.sched is not None else None)
    sched_val = getattr(sched_ist, 'value', sched_ist)
    if sched_val != getattr(SchedStrategy.EXT, 'value', SchedStrategy.EXT):
        sn = _expand_state_for_map(sn, ind, r, old_phases, int(n_phases))

    if n_phases > 1:
        sn = _add_phase_sync_if_needed(sn, ind, r)

    return sn


def _expand_state_for_map(sn, ind, r, old_phases, new_phases):
    """
    Insert zero columns for the new phases of class r into the initial state
    (and the state space, when present) of the stateful node ind.

    References:
        MATLAB: matlab/src/api/sn/sn_nonmarkov_toph.m (expandStateForMAP helper)
    """
    isf = int(sn.nodeToStateful[ind]) if sn.nodeToStateful is not None and ind < len(sn.nodeToStateful) else -1
    if isf < 0 or sn.state is None or len(sn.state) == 0:
        return sn
    state_isf = sn.state[isf] if isinstance(sn.state, (list, tuple)) else sn.state.get(isf)
    if state_isf is None or np.size(state_isf) == 0:
        return sn
    ist = int(sn.nodeToStation[ind])

    V_old = int(np.sum(sn.nvars[ind, :])) if getattr(sn, 'nvars', None) is not None else 0
    K = np.asarray(sn.phasessz[ist, :]).astype(int).ravel()
    K_old = K.copy()
    K_old[r] = old_phases
    sumK_old = int(np.sum(K_old))
    Ks_old = np.concatenate([[0], np.cumsum(K_old)]).astype(int)
    phases_to_add = new_phases - old_phases
    insert_pos = int(Ks_old[r]) + old_phases

    def _widen(mat):
        mat = np.atleast_2d(np.asarray(mat, dtype=float))
        n_rows, cur_cols = mat.shape
        buf_size = max(cur_cols - sumK_old - V_old, 0)
        space_buf = mat[:, :buf_size]
        space_srv = mat[:, buf_size:buf_size + sumK_old]
        space_var = mat[:, buf_size + sumK_old:]
        if phases_to_add > 0:
            space_srv = np.hstack([space_srv[:, :insert_pos],
                                   np.zeros((n_rows, phases_to_add)),
                                   space_srv[:, insert_pos:]])
        return np.hstack([space_buf, space_srv, space_var])

    sn.state[isf] = _widen(state_isf)

    space = getattr(sn, 'space', None)
    if space is not None and len(space) > 0:
        space_isf = space[isf] if isinstance(space, (list, tuple)) else space.get(isf)
        if space_isf is not None and np.size(space_isf) > 0:
            space[isf] = _widen(space_isf)
    return sn


def _add_phase_sync_if_needed(sn, ind, r):
    """
    Append the PHASE/LOCAL synchronization pair of (node ind, class r) to
    sn.sync unless one already exists. The native struct does not store
    sn.sync (the CTMC handler builds it with refresh_sync, which reads the
    updated sn.phases), so nothing is done while sn.sync is None.

    References:
        MATLAB: matlab/src/api/sn/sn_nonmarkov_toph.m (addPhaseSyncIfNeeded helper)
    """
    sync = getattr(sn, 'sync', None)
    if sync is None or not isinstance(sync, list):
        return sn
    from ...constants import EventType
    from ...lang.sync import SyncAction, SyncEvent
    local = sn.nnodes
    for act in sync:
        active = getattr(act, 'active', None)
        if active is not None and active.event == EventType.PHASE and active.node == ind and active.job_class == r:
            return sn
    sync.append(SyncAction(active=SyncEvent(EventType.PHASE, ind, r, float('nan')),
                           passive=SyncEvent(EventType.LOCAL, local, r, 1.0)))
    return sn


def zero_source_metrics(QN, UN, sn):
    """
    Zero the queue length and utilization of every Source station.

    A Source holds no jobs and occupies no server, so both are zero BY
    DISCIPLINE rather than by sign. Applied to the stored result, not to the
    table, so a caller reading the solver's own arrays sees the same thing the
    table does. Solvers otherwise leave arbitrary values in that row (measured
    on an open M/M/1: NC U=1, MAM Q=1, CTMC Q=Inf), which the table layer only
    ever suppressed incidentally, through a threshold on RESPONSE TIME.

    Args:
        QN: (nstations, nclasses) queue-length matrix, or None.
        UN: (nstations, nclasses) utilization matrix, or None.
        sn: NetworkStruct providing nodetype and nodeToStation.

    Returns:
        Tuple ``(QN, UN)``. Both are copied, not mutated.
    """
    if sn is None:
        return QN, UN
    nodetype = getattr(sn, 'nodetype', None)
    node_to_station = getattr(sn, 'nodeToStation', None)
    if nodetype is None or node_to_station is None:
        return QN, UN
    nodetype = np.asarray(nodetype).flatten()
    node_to_station = np.asarray(node_to_station).flatten()
    src = [int(node_to_station[i]) for i in range(min(len(nodetype), len(node_to_station)))
           if nodetype[i] == NodeType.SOURCE and node_to_station[i] >= 0]
    if not src:
        return QN, UN
    out = []
    for M in (QN, UN):
        if M is None:
            out.append(M)
            continue
        M = np.array(M, dtype=float, copy=True)
        if M.ndim == 2:
            M[[i for i in src if i < M.shape[0]], :] = 0.0
        out.append(M)
    return out[0], out[1]


def cap_unstable_open_util(UN, TN, sn):
    """
    Cap the reported utilization of unstable open queueing stations at 1.0.

    A finite-server queueing station serving an open class is unstable when its
    offered load ``rho = sum_r T[i,r] / (nservers[i] * rate[i,r]) >= 1``. Such a
    station is fully saturated, so LINE reports its utilization as 1.0, split
    across classes in proportion to their offered load. ``rho`` is recomputed
    from throughput and service rate so the cap is independent of whatever value
    the solver algorithm left in ``U`` (some leave 0, others the raw rho). Source
    (EXT) and infinite-server / delay (INF) stations are excluded: their
    "utilization" is the mean number of busy servers and may legitimately
    exceed 1.

    Args:
        UN: (nstations, nclasses) per-class utilization matrix.
        TN: (nstations, nclasses) per-class throughput matrix.
        sn: NetworkStruct providing njobs, nservers, rates, sched.

    Returns:
        Tuple ``(UN_capped, any_unstable)``. ``UN`` is copied, not mutated.
    """
    UN = np.array(UN, dtype=float, copy=True)
    TN = np.asarray(TN, dtype=float)
    if UN.ndim != 2 or UN.shape != TN.shape:
        return UN, False

    any_unstable = False
    for i, rho, rho_tot, open_cls in _unstable_open_stations(TN, sn):
        any_unstable = True
        # Station total capped to 1.0, all of it carried by the open classes:
        # a closed class gets the capacity they leave, none (chaos I21/I22).
        UN[i, :] = 0.0
        UN[i, open_cls] = rho[open_cls] / rho[open_cls].sum()
    return UN, any_unstable


def saturate_closed_chains(QN, UN, RN, TN, sn, sat_stations):
    """
    A closed chain gets no capacity at a saturated station (chaos I21/I22,
    decided 2026-11-29), mirroring MATLAB @NetworkSolver/getAvg.m.

    The open classes at a saturated station already offer at least the whole
    server, so a closed job that reaches it is never served: the chain's
    throughput and utilization are 0 everywhere, its population sits at the
    saturated stations it visits (split by visit ratio when there are several),
    and its response time is Inf there and 0 elsewhere. A chain carrying an open
    class is left to the open rule.

    Args:
        QN, UN, RN, TN: (nstations, nclasses) matrices, or None (copied).
        sn: NetworkStruct.
        sat_stations: station indices found saturated by
            ``_unstable_open_stations`` on the ANALYZER's throughputs.

    Returns:
        Tuple ``(QN, UN, RN, TN, stuck)``, ``stuck`` the (M, K) boolean mask of
        cells whose response time became Inf.
    """
    def _copy(X):
        return None if X is None else np.array(X, dtype=float, copy=True)
    QN, UN, RN, TN = _copy(QN), _copy(UN), _copy(RN), _copy(TN)
    shape = next(X.shape for X in (QN, UN, RN, TN) if X is not None)
    stuck_all = np.zeros(shape, dtype=bool)
    sat = sorted(set(int(i) for i in sat_stations))
    visits = getattr(sn, 'visits', None)
    if not sat or not visits:
        return QN, UN, RN, TN, stuck_all
    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    chains = np.atleast_2d(np.asarray(sn.chains))
    st2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    M = shape[0]
    for c in range(chains.shape[0]):
        inchain = np.flatnonzero(chains[c, :])
        if inchain.size == 0 or not np.all(np.isfinite(njobs[inchain])):
            continue
        V = visits.get(c) if isinstance(visits, dict) else visits[c]
        if V is None:
            continue
        V = np.asarray(V, dtype=float)
        Vsat = np.zeros((M, inchain.size))
        for i in sat:
            Vsat[i, :] = V[st2sf[i], inchain]
        if not np.any(Vsat > 0):
            continue
        stuck = Vsat > 0
        for X in (TN, UN):
            if X is not None:
                X[:, inchain] = 0.0
        if QN is not None:
            QN[:, inchain] = njobs[inchain].sum() * Vsat / Vsat.sum()
        if RN is not None:
            RN[:, inchain] = np.where(stuck, np.inf, 0.0)
        stuck_all[:, inchain] = stuck
    return QN, UN, RN, TN, stuck_all


def _station_bounded(sn, i) -> bool:
    """Whether station ``i`` has a binding buffer: its own capacity, a per-class
    capacity, or membership of a finite capacity region. Such a station cannot be
    unstable however heavily it is offered, the excess being blocked or lost."""
    cap = getattr(sn, 'cap', None)
    if cap is not None:
        arr = np.asarray(cap, dtype=float).flatten()
        if i < arr.size and np.isfinite(arr[i]):
            return True
    classcap = getattr(sn, 'classcap', None)
    if classcap is not None:
        # Only an OPEN class's classcap bounds the open queue: a closed class's
        # classcap is its chain population at every station, so counting it
        # skipped every mixed model (chaos I21).
        arr = np.atleast_2d(np.asarray(classcap, dtype=float))
        open_cls = ~np.isfinite(np.asarray(sn.njobs, dtype=float).flatten())
        if (arr.ndim == 2 and i < arr.shape[0] and arr.shape[1] == open_cls.size
                and np.any(np.isfinite(arr[i, open_cls]))):
            return True
    members = getattr(sn, 'regionmembers', None)
    if members:
        for mask in members:
            if mask is None:
                continue
            arr = np.asarray(mask).flatten()
            if i < arr.size and arr[i]:
                return True
    return False


def _station_reneges(sn, i) -> bool:
    """Whether any class at station ``i`` declares reneging, i.e. a waiting job
    may abandon. Such a station has a bounded queue at every offered load."""
    cls = getattr(sn, 'impatienceClass', None)
    if cls is None:
        return False
    arr = np.asarray(cls)
    if arr.ndim != 2 or i >= arr.shape[0]:
        return False
    from ...lang.base import ImpatienceType
    return bool(np.any(arr[i, :] == int(ImpatienceType.RENEGING)))


def _service_job_rate(sn, i, r, rate):
    """Jobs completed per unit busy time at station i for class r.

    For a BULK server (a BMAP service, D0 plus one block D_b per batch size b)
    sn.rates is the EVENT rate, while throughput counts jobs: a firing completes
    up to b of them. Reading the event rate called a stable bulk server
    saturated and overwrote its queue length with Inf. The job rate is
    pi * sum_b b*D_b * e, pi the stationary vector of sum_b D_b.
    """
    from ...constants import ProcessType
    try:
        pid = np.asarray(sn.procid)[i, r]
        pid = int(getattr(pid, 'value', pid))
    except (AttributeError, IndexError, TypeError, ValueError):
        return rate
    if pid != int(ProcessType.BMAP.value):
        return rate
    try:
        D = [np.atleast_2d(np.asarray(Dk, dtype=float)) for Dk in sn.proc[i][r]]
    except (IndexError, TypeError, KeyError):
        return rate
    if len(D) < 3:
        return rate
    Q = sum(D)
    n = Q.shape[0]
    A = np.vstack([Q.T, np.ones((1, n))])
    b = np.zeros(n + 1)
    b[-1] = 1.0
    pi = np.linalg.lstsq(A, b, rcond=None)[0]
    jobs = sum(k * D[k] for k in range(1, len(D)))
    return float(pi @ jobs @ np.ones(n))


def _unstable_open_stations(TN, sn):
    """Yield ``(i, rho, rho_tot, open_cls)`` for every finite-server queueing
    station i whose offered load from open classes is >= 1 (saturated).
    ``rho`` is the per-class offered load vector recomputed from throughput and
    service rate; ``open_cls`` is the boolean open-class mask. Source (EXT) and
    infinite-server (INF) stations are skipped."""
    TN = np.asarray(TN, dtype=float)
    if TN.ndim != 2:
        return

    njobs = np.asarray(sn.njobs, dtype=float).flatten()
    open_cls = ~np.isfinite(njobs)
    if not np.any(open_cls):
        return

    nservers = np.asarray(sn.nservers, dtype=float).flatten()
    rates = np.asarray(sn.rates, dtype=float)
    M, K = TN.shape
    for i in range(M):
        c = nservers[i] if i < len(nservers) else 1.0
        if not np.isfinite(c) or c <= 0:
            continue  # infinite-server / delay station: never capped
        try:
            sched_name = getattr(sn.sched[i], 'name', None)
        except (IndexError, KeyError, TypeError):  # no scheduling entry for this station
            sched_name = None
        if sched_name in ('INF', 'EXT'):
            continue  # delay (INF) or source (EXT) station
        # AN ORDER-INDEPENDENT STATION IS NOT JUDGED BY sn.rates. Its rate is
        # the whole function mu(n); sn.rates holds only the single-job rate
        # mu([r]), so T/(c*rate) calls an OI M/M/3 (mu(n) = min(|n|,3), one
        # nominal server) saturated at a load of 2. Whoever solved the station
        # decided its stability from mu itself (the analytical OI route reports
        # inf there; CTMC/LDES cap it with a buffer). A Matching (FCFM) station
        # has no server at all: its stability is NCond on the compatibility
        # graph, decided by its own solver.
        if sched_name in ('OI', 'PAS', 'FCFM'):
            continue
        # A STATION WITH A BINDING BUFFER CANNOT BE UNSTABLE, however heavily it
        # is offered: the buffer bounds the queue and the excess is blocked or
        # lost. rho = T/(c*rate) reaches exactly 1 at such a station -- that is
        # what a saturated server WITH a finite buffer looks like -- so without
        # this the queue length of an M/M/1/K in overload is reported as Inf
        # while the solver's own answer is the cap.
        if _station_bounded(sn, i):
            continue
        # A STATION CUSTOMERS ABANDON CANNOT BE UNSTABLE, however heavily it is
        # offered: reneging bounds the queue, the excess leaving instead of
        # accumulating. rho = T/(c*rate) reaches exactly 1 there -- that is what
        # a saturated server WITH abandonment looks like -- so without this the
        # Erlang A queue length that qsys_erlanga and qsys_ggisgi_fluid compute
        # exactly would be overwritten with Inf.
        if _station_reneges(sn, i):
            continue
        # A load-dependent station serves faster than its nominal rate; without
        # the peak scaling the test reads the rate at population one and calls a
        # stable station saturated (e.g. the discrete-time p(n)=p*min(n,s)
        # server of Daduna's example 2.10).
        lldpeak = 1.0
        lld = getattr(sn, 'lldscaling', None)
        if lld is not None and np.size(lld) > 0:
            arr = np.asarray(lld, dtype=float)
            if arr.ndim == 2 and arr.shape[0] > i:
                row = arr[i, :]
                row = row[np.isfinite(row) & (row > 0)]
                if row.size > 0:
                    lldpeak = float(row.max())
        rho = np.zeros(K)
        has_open = False
        for r in range(K):
            if (i < rates.shape[0] and r < rates.shape[1]
                    and rates[i, r] > 0 and TN[i, r] > 0):
                rho[r] = TN[i, r] / (c * lldpeak * _service_job_rate(sn, i, r, rates[i, r]))
                if open_cls[r]:
                    has_open = True
        rho_open = float(rho[open_cls].sum())
        rho_tot = float(rho.sum())
        if has_open and rho_open >= 1.0 and rho_tot > 0:
            yield i, rho, rho_tot, open_cls


def saturate_unstable_open_metrics(QN, RN, TN, sn):
    """
    Sanitize per-station metrics at unstable (saturated) open stations.

    Analytical open-queue formulas diverge when the offered load rho >= 1:
    fixed-point algorithms leave overflow-scale garbage in QN/RN. At every
    saturated station the open classes have unbounded queue length and response
    time, reported Inf.

    THROUGHPUT IS LEFT AS THE ANALYZER COMPUTED IT, i.e. the offered rate, which
    is what getAvg.m and the JAR both report (measured on
    test_gallery_hyperl1_feedback: Tput 10, not the service capacity 2). Rescaling
    it to the capacity was a python-only rule and made the station's Tput and
    ArvR describe two different flows.

    Args:
        QN, RN, TN: (nstations, nclasses) metric matrices (copied, not mutated).
        sn: NetworkStruct providing njobs, nservers, rates, sched.

    Returns:
        Tuple ``(QN, RN, TN, any_unstable)``.
    """
    QN = np.array(QN, dtype=float, copy=True)
    RN = np.array(RN, dtype=float, copy=True)
    TN = np.array(TN, dtype=float, copy=True)
    if QN.ndim != 2 or QN.shape != TN.shape:
        return QN, RN, TN, False

    any_unstable = False
    for i, rho, _, open_cls in _unstable_open_stations(TN, sn):
        any_unstable = True
        # Open classes saturate the station: unbounded backlog.
        for r in range(QN.shape[1]):
            if open_cls[r] and rho[r] > 0:
                QN[i, r] = np.inf
                if RN.shape == QN.shape:
                    RN[i, r] = np.inf
    return QN, RN, TN, any_unstable


def sn_rt_stations(sn: NetworkStruct):
    """Station-to-station routing probabilities and per-station visits.

    ``sn.rt`` and ``sn.visits`` are indexed by STATEFUL node, so a solver that
    writes traffic equations over stations and indexes them by station index
    silently reads the wrong rows as soon as the model owns a stateful node
    that is not a station (Router, Cache, stateful class switch). The returned
    routing matrix absorbs those nodes,

        Pst = P_AA + P_AB * (I - P_BB)^-1 * P_BA,

    with A the station rows in station order and B the remaining stateful rows,
    which is exact because a non-station stateful node holds no jobs: it passes
    every arrival on instantaneously. When every stateful node is a station the
    result is ``sn.rt`` unchanged.

    Args:
        sn: NetworkStruct

    Returns:
        Tuple ``(rt_stations, visits_stations)`` of shapes (M*K, M*K) and (M, K).
    """
    K = int(sn.nclasses)
    M = int(sn.nstations)
    S = int(sn.nstateful)
    stationToStateful = np.asarray(sn.stationToStateful).ravel().astype(int)

    is_st = np.zeros(S, dtype=bool)
    is_st[stationToStateful] = True

    A = np.concatenate([stationToStateful[ist] * K + np.arange(K) for ist in range(M)]) \
        if M > 0 else np.zeros(0, dtype=int)
    B = np.concatenate([isf * K + np.arange(K) for isf in range(S) if not is_st[isf]]) \
        if S > int(is_st.sum()) else np.zeros(0, dtype=int)

    P = np.asarray(sn.rt, dtype=float)
    if B.size == 0:
        rtst = P[np.ix_(A, A)]
    else:
        rtst = P[np.ix_(A, A)] + P[np.ix_(A, B)] @ np.linalg.solve(
            np.eye(B.size) - P[np.ix_(B, B)], P[np.ix_(B, A)])

    Vall = np.zeros((S, K))
    if sn.visits:
        for c in sn.visits:
            Vall = Vall + np.asarray(sn.visits[c], dtype=float).reshape(S, K)
    Vst = Vall[stationToStateful, :]
    return rtst, Vst

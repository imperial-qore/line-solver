"""
Flow-Equivalent Server (FES) Analysis.

Native Python implementations for Flow-Equivalent Server analysis,
which allows decomposition of complex queueing networks by replacing
subnetworks with equivalent load-dependent servers.

Key functions:
    fes_aggregate: Aggregate a station subset into a Flow-Equivalent Server
    fes_aggregate_with_options: Aggregate with custom options
    fes_validate: Validate FES topology
    fes_compute_throughputs: Compute throughputs using FES decomposition
    fes_build_isolated: Build isolated subsystem for FES analysis

References:
    Original MATLAB: matlab/src/api/fes/fes_*.m
    JAR: jar/src/main/java/jline/api/fes/FESAggregator.java
    Chandy, Herzog, Woo, "Parametric analysis of queueing networks", 1975
"""

import numpy as np
from typing import Tuple, Optional, Dict, Any, List
from dataclasses import dataclass
from collections import deque
from line_solver.api.io.errors import LineInputError, LineUnsupportedError, LineUnsupportedValueError


@dataclass
class FesResult:
    """Result of FES throughput computation."""
    throughput: np.ndarray  # Throughput per chain
    queue_length: np.ndarray  # Queue lengths
    response_time: np.ndarray  # Response times


def fes_aggregate(model, station_subset):
    """
    Aggregate a station subset into a Flow-Equivalent Server.

    Replaces the specified stations in a closed product-form queueing network
    with a single FES station. The FES has per-class class-dependent service
    rates beta_{i,r}(n) computed from MVA throughputs of the isolated subnetwork
    for all reachable population vectors.

    Args:
        model: LINE Network model (Python native).
            Must be a closed product-form queueing network.
        station_subset: List of Station objects to aggregate.

    Returns:
        dict with keys:
            - fes_model: New Network with the FES station replacing the subset.
            - fes_station: Reference to the FES Queue station in the new model.
            - deagg_info (dict): Deaggregation information.
    """
    return fes_aggregate_with_options(model, station_subset)


def fes_aggregate_with_options(model, station_subset, solver='mva',
                                cutoffs=None, verbose=False,
                                solver_options=None, throughput_table=None):
    """
    Aggregate a station subset into a Flow-Equivalent Server with custom options.

    The aggregation is exact when the isolated subnetwork is product-form. When
    it is not (priority, or FCFS with non-exponential service, for instance)
    the FES rates must come from a solver that does not assume product form
    (``solver``) or from measurements (``throughput_table``), and the
    decomposition is then an approximation (Lazowska et al. 1984, 8.5).

    Args:
        model: LINE Network model (Python native).
        station_subset: List of Station objects to aggregate.
        solver (str): Solver for the isolated subnetwork: 'mva' (default,
            product-form recursion on the demands), or 'ctmc', 'ssa', 'jmt',
            'ldes', which rebuild the subset as a closed Network with the
            original scheduling, servers, service distributions and priorities
            and solve it at every population state.
        cutoffs (numpy.ndarray or None): Per-class population cutoffs (1 x K).
            If None, uses the total population per class.
        verbose (bool): If True, print progress. Default: False.
        solver_options (dict or None): Options passed to that solver (e.g. seed,
            samples); ignored by 'mva'. 'verbose' defaults to False, since there
            is one solve per population state.
        throughput_table (list or None): Measured FES rates, K vectors of length
            prod(cutoffs+1) indexed by ljd_linearize: entry [r][idx-1] is the
            rate at which class-r jobs leave the subnetwork when it holds
            population ljd_delinearize(idx, cutoffs). Used as given (it is the
            FES rate, the same quantity deagg_info['throughput_table'] returns),
            and overrides ``solver``.

    Returns:
        dict with keys:
            - fes_model: New Network with the FES station.
            - fes_station: Reference to the FES Queue station.
            - deagg_info (dict): Deaggregation information, including
              'solver' (solver name or 'measured') and 'isolated_qtable' /
              'isolated_utable' (per-state M_sub x K metrics of the isolated
              subnetwork for the non-'mva' solvers, empty lists otherwise).
    """
    from ...lang.network import Network
    from ...lang.nodes import Queue, Delay
    from ...lang.classes import ClosedClass
    from ...lang.base import SchedStrategy
    from ...distributions.continuous import Exp, Disabled
    from ..pfqn.ljd import ljd_linearize
    from line_solver.lib.kpctoolbox.mc import dtmc_stochcomp

    # Validate inputs
    _validate_inputs(model, station_subset)

    # Get network structure
    sn = model.get_struct()
    M = sn.nstations
    K = sn.nclasses

    # Get station indices for subset
    model_stations = model.get_stations()
    subset_indices = np.zeros(len(station_subset), dtype=int)
    for i, sub_station in enumerate(station_subset):
        for j in range(M):
            if sub_station is model_stations[j]:
                subset_indices[i] = j
                break

    # Get complement indices
    all_indices = set(range(M))
    complement_indices = np.array(sorted(all_indices - set(subset_indices)), dtype=int)

    # Set cutoffs
    njobs = np.asarray(sn.njobs).flatten()
    if cutoffs is not None:
        cutoffs = np.asarray(cutoffs).flatten()
    else:
        cutoffs = njobs.copy()
    cutoffs = cutoffs.astype(int)
    solver = str(solver).lower()
    if throughput_table is None and solver not in _FES_SOLVERS:
        raise LineInputError(
            "options.solver '%s' is not supported: use 'mva', 'ctmc', 'ssa', "
            "'jmt' or 'ldes'." % solver, error_id='LINE:input:Option')
    solver_options = dict(solver_options) if solver_options else {}
    solver_options.setdefault('verbose', False)  # one solve per population state

    # Build rt index sets (0-based in Python native)
    rt = np.asarray(sn.rt)
    station_to_stateful = np.asarray(sn.stationToStateful).astype(int)

    subset_rt_indices = []
    for i in subset_indices:
        isf = station_to_stateful[i]
        for k in range(K):
            subset_rt_indices.append(isf * K + k)

    complement_rt_indices = []
    for i in complement_indices:
        isf = station_to_stateful[i]
        for k in range(K):
            complement_rt_indices.append(isf * K + k)

    rates_sn = np.asarray(sn.rates, dtype=float)

    # Compute stochastic complements
    stoch_comp_subset = dtmc_stochcomp(rt, np.array(subset_rt_indices, dtype=int))
    stoch_comp_complement = dtmc_stochcomp(rt, np.array(complement_rt_indices, dtype=int))

    # Build isolated subnetwork
    isolated_model = _build_isolated_model(
        model, station_subset, subset_indices, stoch_comp_subset, sn
    )

    L_iso, mi_iso, visits_iso, isDelay_iso, P_iso = fes_build_isolated(
        sn, subset_indices, stoch_comp_subset)

    # Throughputs for all population states. Three sources, in order of
    # precedence: a measured table, a non-product-form solve of the isolated
    # subnetwork, or the product-form recursion on its demands.
    Qtab_iso, Utab_iso = [], []
    if throughput_table is not None:
        throughput_table = _fes_measured_table(throughput_table, cutoffs, K)
        fes_source = 'measured'
    elif solver == 'mva':
        throughput_table = _compute_throughputs(
            isolated_model, cutoffs, sn, solver, verbose
        )
        fes_source = 'mva'
    else:
        throughput_table, Qtab_iso, Utab_iso = _fes_solved_tables(
            model, subset_indices, P_iso, visits_iso, cutoffs, solver,
            solver_options, verbose)
        fes_source = solver

    # NORTON ESCAPE FACTOR (MATLAB aggregateFES). The tables above are the
    # subnetwork throughput per unit visit to its first station, which counts
    # internal circulation; the FES rate is the rate at which jobs LEAVE the
    # subnetwork, i.e. that throughput times escape(r) = sum_j V_jr * pexit_j.
    # A measured table is already an exit rate, so it is not scaled again.
    from ...constants import GlobalConstants as _GC
    escape = np.zeros(K)
    for r in range(K):
        for a, j in enumerate(subset_indices):
            Vjr = L_iso[a, r] * rates_sn[j, r] if np.isfinite(rates_sn[j, r]) else np.nan
            isf_j = station_to_stateful[j]
            pexit = 0.0
            for i in complement_indices:
                isf_i = station_to_stateful[i]
                pexit += rt[isf_j * K + r, isf_i * K + r]
            if np.isfinite(Vjr):
                escape[r] += Vjr * pexit
        if escape[r] > _GC.FineTol and fes_source != 'measured':
            throughput_table[r] = np.asarray(throughput_table[r], dtype=float) * escape[r]

    if verbose:
        print(f"Norton escape factors per class: {np.array2string(escape, precision=4)}")

    # Create the FES model
    model_name = model.name
    fes_model = Network(f"{model_name}_FES")

    # Copy complement stations
    station_map = {}
    model_classes = model.get_classes()
    rates = np.asarray(sn.rates)

    for i in complement_indices:
        orig_station = model_stations[i]
        if isinstance(orig_station, Delay):
            new_station = Delay(fes_model, orig_station.name)
        elif isinstance(orig_station, Queue):
            sched = orig_station.get_sched_strategy()
            new_station = Queue(fes_model, orig_station.name, sched)
            nservers = orig_station.getNumberOfServers()
            if nservers < float('inf'):
                new_station.setNumberOfServers(nservers)
        else:
            raise LineUnsupportedValueError(f"Unsupported station type: {type(orig_station)}", error_id='LINE:unsupported:NodeType')
        station_map[i] = new_station

    # Create FES station (PS, 1 server)
    fes_station = Queue(fes_model, "FES", SchedStrategy.PS)
    fes_station.setNumberOfServers(1)

    # Create job classes
    ref_station = station_map[complement_indices[0]] if len(complement_indices) > 0 else fes_station
    new_classes = []
    for k in range(K):
        orig_class = model_classes[k]
        population = int(njobs[k])
        class_name = orig_class.name
        new_class = ClosedClass(fes_model, class_name, population, ref_station, 0)
        new_classes.append(new_class)

    # Set service distributions for complement stations
    for i in complement_indices:
        new_station = station_map[i]
        for k in range(K):
            rate = rates[i, k]
            if rate > 0 and not np.isnan(rate):
                new_station.setService(new_classes[k], Exp(rate))
            else:
                new_station.setService(new_classes[k], Disabled())

    # Set FES base service rate Exp(1.0); the class-dependence handle provides
    # the actual rate
    for k in range(K):
        fes_station.setService(new_classes[k], Exp(1.0))

    # Store throughputs directly as the class-dependent rates (same as MATLAB).
    # The convolution algorithm uses X_m(n) = (L / mu_km(n)) * X_m(n-e_k)
    # where mu_km(n) = throughput of the subnetwork at population n.
    table_size = _compute_table_size(cutoffs)
    scaling_table = []
    for k in range(K):
        st_table = np.zeros(table_size)
        for idx in range(table_size):
            tput = throughput_table[k][idx]
            if tput >= _GC.FineTol:
                st_table[idx] = tput
            else:
                st_table[idx] = _GC.FineTol  # Small positive value for zero throughput
        scaling_table.append(st_table)

    # Install the FES rates as a per-class class-dependence function
    # beta_{i,r}(n) = X_r(n), i.e. Sauer's chain-dependent service rate
    # mu_{r,i}(n) (Sauer 1983, eq. (40)). The handle indexes the linearized
    # table and clamps the population to the cutoffs it was built on.
    from ..pfqn.ljd import fes_beta_handle
    from ..pfqn.conv import _cd_peak_scaling
    fes_beta = fes_beta_handle(scaling_table, cutoffs)
    # Peak per-class FES rate = normalizer for Util = T*S/peak (the FES rates are
    # Sauer's chain-dependent service rates; their lattice peak plays the role of
    # the effective server count).
    import numpy as _np
    _cut = _np.asarray(cutoffs, dtype=int) if cutoffs is not None else _np.ones(len(scaling_table), dtype=int)
    fes_peak = _cd_peak_scaling(fes_beta, _cut, len(scaling_table))
    fes_station.set_class_dependence(fes_beta, fes_peak)

    # Build routing matrix
    nodes = fes_model.get_nodes()
    n_nodes = len(nodes)

    # Find FES node index
    fes_node_idx = 0
    for n in range(n_nodes):
        if nodes[n] is fes_station:
            fes_node_idx = n
            break

    # Build node index mapping for complement stations
    complement_node_map = {}
    for i in complement_indices:
        station = station_map[i]
        for n in range(n_nodes):
            if nodes[n] is station:
                complement_node_map[i] = n
                break

    # Set routing probabilities
    # Use ORIGINAL routing matrix (not stochastic complement) for the FES model.
    # The stochastic complement absorbs the subset into self-loops on the complement,
    # which is wrong for FES routing (we replace subset with FES, not absorb it).
    P = fes_model.init_routing_matrix()

    M_sub = len(subset_indices)
    M_comp = len(complement_indices)

    for k in range(K):
        Pk = np.zeros((n_nodes, n_nodes))

        # 1. Routes within complement: use ORIGINAL routing matrix
        for i in complement_indices:
            if i not in complement_node_map:
                continue
            i_node = complement_node_map[i]
            isf_i = station_to_stateful[i]

            for j in complement_indices:
                if j not in complement_node_map:
                    continue
                j_node = complement_node_map[j]
                isf_j = station_to_stateful[j]

                rt_idx_i = isf_i * K + k
                rt_idx_j = isf_j * K + k

                if rt_idx_i < rt.shape[0] and rt_idx_j < rt.shape[1]:
                    prob = rt[rt_idx_i, rt_idx_j]
                    if prob > 1e-10:
                        Pk[i_node, j_node] = prob

        # 2. Routes from complement to FES: sum of original routes to subset stations
        for i in complement_indices:
            if i not in complement_node_map:
                continue
            i_node = complement_node_map[i]
            isf_i = station_to_stateful[i]

            for j in subset_indices:
                isf_j = station_to_stateful[j]
                rt_idx_i = isf_i * K + k
                rt_idx_j = isf_j * K + k

                if rt_idx_i < rt.shape[0] and rt_idx_j < rt.shape[1]:
                    prob = rt[rt_idx_i, rt_idx_j]
                    if prob > 1e-10:
                        Pk[i_node, fes_node_idx] += prob

        # 3. Routes from FES to complement, as MATLAB aggregateFES: the exit
        # distribution weighted by the subset visit ratios,
        # P(FES -> j) proportional to sum_i V_ik * rt(i, j). This is the flow
        # leaving the subnetwork towards j, and with the Norton escape factor on
        # the FES rate it reproduces the subnetwork's departure process.
        visit_ratios = visits_iso[:, k]
        for j in complement_indices:
            if j not in complement_node_map:
                continue
            j_node = complement_node_map[j]
            isf_j = station_to_stateful[j]
            prob_sum = 0.0
            for si, i in enumerate(subset_indices):
                isf_i = station_to_stateful[i]
                rt_idx_i = isf_i * K + k
                rt_idx_j = isf_j * K + k
                if rt_idx_i < rt.shape[0] and rt_idx_j < rt.shape[1]:
                    prob_sum += visit_ratios[si] * rt[rt_idx_i, rt_idx_j]
            if prob_sum > _GC.FineTol:
                Pk[fes_node_idx, j_node] = prob_sum

        # Normalize rows (should already sum to 1 but ensure numerical stability)
        for n in range(n_nodes):
            row_sum = np.sum(Pk[n, :])
            if row_sum > 1e-10:
                Pk[n, :] /= row_sum

        # Set routing for this class (same-class routing, no class switching)
        P.set(new_classes[k], new_classes[k], Pk)

    # Link the model
    fes_model.link(P)

    # Build deaggregation info
    deagg_info = {
        'original_model': model,
        'station_subset': station_subset,
        'subset_indices': subset_indices,
        'complement_indices': complement_indices,
        'throughput_table': scaling_table,
        'cutoffs': cutoffs,
        'stoch_comp_subset': stoch_comp_subset,
        'stoch_comp_complement': stoch_comp_complement,
        'isolated_model': isolated_model,
        'isolated_demands': L_iso,
        'isolated_servers': mi_iso,
        'isolated_visits': visits_iso,
        'isolated_is_delay': isDelay_iso,
        'fes_node_idx': fes_node_idx,
        'solver': fes_source,
        'isolated_qtable': Qtab_iso,
        'isolated_utable': Utab_iso,
    }

    return {
        'fes_model': fes_model,
        'fes_station': fes_station,
        'deagg_info': deagg_info,
    }


def _validate_inputs(model, station_subset):
    """Validate inputs for FES aggregation."""
    from ...lang.nodes import Queue, Delay

    if not station_subset:
        raise LineInputError("Station subset cannot be empty", error_id='LINE:input:Argument')

    sn = model.get_struct()
    njobs = np.asarray(sn.njobs).flatten()

    # Check closed network
    for k in range(sn.nclasses):
        if np.isinf(njobs[k]):
            raise LineUnsupportedError("FES aggregation only applies to closed queueing networks", error_id='LINE:unsupported:OpenClass')

    model_stations = model.get_stations()
    if len(station_subset) >= len(model_stations):
        raise LineInputError("Cannot aggregate all stations", error_id='LINE:input:Argument')

    # Validate each station
    for station in station_subset:
        if not isinstance(station, (Queue, Delay)):
            raise LineUnsupportedError("FES aggregation only supports Queue and Delay stations", error_id='LINE:unsupported:NodeType')
        found = False
        for ms in model_stations:
            if station is ms:
                found = True
                break
        if not found:
            station_name = station.name
            raise LineInputError(f"Station {station_name} does not belong to the model", error_id='LINE:input:Argument')

    if len(set(id(st) for st in station_subset)) != len(station_subset):
        raise LineInputError("Station subset contains duplicate stations", error_id='LINE:input:Argument')


def _build_isolated_model(model, station_subset, subset_indices, stoch_comp_s, sn):
    """Build isolated subnetwork from station subset."""
    from ...lang.network import Network
    from ...lang.nodes import Queue, Delay
    from ...lang.classes import ClosedClass
    from ...lang.base import SchedStrategy
    from ...distributions.continuous import Exp, Disabled

    K = sn.nclasses
    M_sub = len(station_subset)
    rates = np.asarray(sn.rates)
    model_classes = model.get_classes()
    model_name = model.name

    isolated_model = Network(f"{model_name}_isolated")

    # Create new stations
    new_stations = []
    for i in range(M_sub):
        orig_station = station_subset[i]
        if isinstance(orig_station, Delay):
            new_station = Delay(isolated_model, orig_station.name)
        elif isinstance(orig_station, Queue):
            sched = orig_station.get_sched_strategy()
            new_station = Queue(isolated_model, orig_station.name, sched)
            nservers = orig_station.getNumberOfServers()
            if nservers < float('inf'):
                new_station.setNumberOfServers(nservers)
        else:
            raise LineUnsupportedError("Unsupported station type", error_id='LINE:unsupported:NodeType')
        new_stations.append(new_station)

    # Create closed classes with population 1 (updated during enumeration)
    ref_station = new_stations[0]
    new_classes = []
    for k in range(K):
        orig_class = model_classes[k]
        class_name = orig_class.name
        new_class = ClosedClass(isolated_model, class_name, 1, ref_station, 0)
        new_classes.append(new_class)

    # Set service distributions
    for i in range(M_sub):
        orig_idx = subset_indices[i]
        new_station = new_stations[i]
        for k in range(K):
            rate = rates[orig_idx, k]
            # MATLAB fes_build_isolated: L = 0 when rate is NaN, <= 0 or Inf
            if rate > 0 and not np.isnan(rate) and not np.isinf(rate):
                new_station.setService(new_classes[k], Exp(rate))
            else:
                new_station.setService(new_classes[k], Disabled())

    # Build routing from stochastic complement
    nodes = isolated_model.get_nodes()
    n_nodes = len(nodes)

    station_to_node = np.zeros(M_sub, dtype=int)
    for i in range(M_sub):
        for n in range(n_nodes):
            if nodes[n] is new_stations[i]:
                station_to_node[i] = n
                break

    P = isolated_model.init_routing_matrix()

    for k in range(K):
        Pk = np.zeros((n_nodes, n_nodes))

        for i in range(M_sub):
            row_idx = i * K + k
            i_node = station_to_node[i]

            for j in range(M_sub):
                col_idx = j * K + k
                j_node = station_to_node[j]

                if row_idx < stoch_comp_s.shape[0] and col_idx < stoch_comp_s.shape[1]:
                    prob = stoch_comp_s[row_idx, col_idx]
                    if prob > 1e-10:
                        Pk[i_node, j_node] = prob

            # Normalize row
            row_sum = np.sum(Pk[i_node, :])
            if row_sum > 1e-10:
                Pk[i_node, :] /= row_sum
            else:
                # Self-loop if no routing
                Pk[i_node, i_node] = 1.0

        P.set(new_classes[k], new_classes[k], Pk)

    isolated_model.link(P)
    return isolated_model


def _compute_throughputs(isolated_model, cutoffs, sn, solver_name, verbose):
    """Compute throughputs for all population states using BFS enumeration."""
    from ..pfqn.ljd import ljd_linearize
    from ..pfqn.mvald import pfqn_mvams

    K = sn.nclasses
    table_size = _compute_table_size(cutoffs)

    # Initialize per-class throughput tables
    throughput_table = []
    for k in range(K):
        throughput_table.append(np.zeros(table_size))

    # Get isolated model structure for pfqn_mva
    iso_sn = isolated_model.get_struct()
    iso_rates = np.asarray(iso_sn.rates)
    iso_nservers = np.asarray(iso_sn.nservers).flatten()
    iso_M = iso_sn.nstations

    # Separate Delay (INF servers) from Queue stations for pfqn_mva
    # pfqn_mva takes L (demands at queues), N (population), Z (think times)
    from ...lang.base import SchedStrategy
    delay_indices = []
    queue_indices = []
    for i in range(iso_M):
        if iso_sn.sched.get(i) == SchedStrategy.INF or np.isinf(iso_nservers[i]):
            delay_indices.append(i)
        else:
            queue_indices.append(i)

    # BFS enumeration of all population states
    visited = set()
    queue = deque()
    zero_state = tuple([0] * K)
    queue.append(zero_state)

    while queue:
        nvec = queue.popleft()
        if nvec in visited:
            continue
        visited.add(nvec)

        nvec_arr = np.array(nvec, dtype=int)
        total_pop = sum(nvec)

        idx = ljd_linearize(nvec_arr, cutoffs)

        if total_pop == 0:
            # Zero population: throughput is 0
            for k in range(K):
                throughput_table[k][idx - 1] = 0.0  # ljd_linearize returns 1-based
        else:
            # Build demands and think times for the MVA solve. A failure is
            # NOT caught: an FES table silently filled with zeros is a wrong
            # aggregate, not a degraded one, and every downstream beta_r(n)
            # reads it as "the subnetwork serves nothing".
            # L = service demands at queue stations (M_queues x K)
            # Z = think times at delay stations (1 x K)
            N = nvec_arr.astype(float)

            # Compute visits for the isolated model
            # For a closed network, visits are derived from the routing matrix
            iso_sn_fresh = isolated_model.get_struct()
            iso_visits = None
            if hasattr(iso_sn_fresh, 'visits') and iso_sn_fresh.visits is not None:
                # visits is a list of per-chain visit matrices
                # For single-chain (no class switching), aggregate visits
                nchains = len(iso_sn_fresh.visits)
                iso_visits = np.zeros((iso_sn_fresh.nstateful, K))
                for c in range(nchains):
                    if iso_sn_fresh.visits[c] is not None:
                        v = np.asarray(iso_sn_fresh.visits[c])
                        iso_visits[:v.shape[0], :v.shape[1]] += v

            # Build L (demands) and Z (think times) from rates and visits
            if iso_visits is not None:
                # Demands = visits / rate (i.e., visits * service_time)
                Z = np.zeros(K)
                L_list = []
                mi_list = []
                for i in queue_indices:
                    isf = int(iso_sn_fresh.stationToStateful[i])
                    demands = np.zeros(K)
                    for k_cls in range(K):
                        rate = iso_rates[i, k_cls]
                        visit = iso_visits[isf, k_cls] if isf < iso_visits.shape[0] else 0.0
                        if rate > 0 and not np.isnan(rate) and visit > 0:
                            demands[k_cls] = visit / rate
                    L_list.append(demands)
                    mi_list.append(iso_nservers[i])

                for i in delay_indices:
                    isf = int(iso_sn_fresh.stationToStateful[i])
                    for k_cls in range(K):
                        rate = iso_rates[i, k_cls]
                        visit = iso_visits[isf, k_cls] if isf < iso_visits.shape[0] else 0.0
                        if rate > 0 and not np.isnan(rate) and visit > 0:
                            Z[k_cls] += visit / rate

                if len(L_list) > 0:
                    L = np.array(L_list)
                    mi = np.array(mi_list)
                else:
                    # All delays, no queues
                    L = np.zeros((1, K))
                    mi = np.array([1.0])
                    # With only delays, throughput = N / Z
                    for k_cls in range(K):
                        if Z[k_cls] > 0 and N[k_cls] > 0:
                            throughput_table[k_cls][idx - 1] = N[k_cls] / Z[k_cls]
                        else:
                            throughput_table[k_cls][idx - 1] = 0.0
                    # Skip pfqn_mva call
                    # Add neighboring states
                    for k_cls in range(K):
                        if nvec[k_cls] < cutoffs[k_cls]:
                            new_state = list(nvec)
                            new_state[k_cls] += 1
                            new_state_t = tuple(new_state)
                            if new_state_t not in visited:
                                queue.append(new_state_t)
                    continue

                # pfqn_mva's `mi` is NOT a server count -- it enters only as
                # the additive term of C(i,s)=L(i,s)*(mi(i)+Qarv), so passing
                # the real multiplicity INFLATES the residence time instead of
                # adding servers. pfqn_mvams forwards to pfqn_mva when every
                # station is a single server and to the load-dependent
                # recursion with mu(i,n)=min(n,S(i)) when one is not.
                # See _kb/03-api-layer.md (pfqn_mva: mi is not S).
                XN, QN, UN, CN, _lG = pfqn_mvams(
                    np.zeros(K), L, N, Z, np.ones(L.shape[0]), mi)

                # Extract system throughputs
                XN_flat = np.asarray(XN).flatten()
                for k_cls in range(K):
                    if nvec[k_cls] > 0 and k_cls < len(XN_flat):
                        throughput_table[k_cls][idx - 1] = XN_flat[k_cls]
                    else:
                        throughput_table[k_cls][idx - 1] = 0.0
            else:
                # Fallback: use rates directly as demands (visits = 1)
                Z = np.zeros(K)
                L_list = []
                mi_list = []
                for i in queue_indices:
                    demands = np.zeros(K)
                    for k_cls in range(K):
                        rate = iso_rates[i, k_cls]
                        if rate > 0 and not np.isnan(rate):
                            demands[k_cls] = 1.0 / rate
                    L_list.append(demands)
                    mi_list.append(iso_nservers[i])

                for i in delay_indices:
                    for k_cls in range(K):
                        rate = iso_rates[i, k_cls]
                        if rate > 0 and not np.isnan(rate):
                            Z[k_cls] += 1.0 / rate

                L = np.array(L_list) if L_list else np.zeros((1, K))
                mi = np.array(mi_list) if mi_list else np.array([1.0])

                # `mi` is the additive C=L*(mi+Qarv) term, not a server
                # count: multiservers go through pfqn_mvams (see above)
                XN, QN, UN, CN, _lG = pfqn_mvams(
                    np.zeros(K), L, N, Z, np.ones(L.shape[0]), mi)
                XN_flat = np.asarray(XN).flatten()
                for k_cls in range(K):
                    if nvec[k_cls] > 0 and k_cls < len(XN_flat):
                        throughput_table[k_cls][idx - 1] = XN_flat[k_cls]
                    else:
                        throughput_table[k_cls][idx - 1] = 0.0

            if verbose:
                print(f"  FES: nvec={nvec_arr}, X={[throughput_table[k][idx-1] for k in range(K)]}")


        # Add neighboring states
        for k_cls in range(K):
            if nvec[k_cls] < cutoffs[k_cls]:
                new_state = list(nvec)
                new_state[k_cls] += 1
                new_state_t = tuple(new_state)
                if new_state_t not in visited:
                    queue.append(new_state_t)

    return throughput_table


def _compute_table_size(cutoffs):
    """Compute total table size from cutoffs."""
    size = 1
    for k in range(len(cutoffs)):
        size *= (int(cutoffs[k]) + 1)
    return size


_FES_SOLVERS = ('mva', 'ctmc', 'ssa', 'jmt', 'ldes')


def _fes_measured_table(tab, cutoffs, K):
    """Validate a user-supplied (measured) FES rate table.

    Lazowska et al. (1984, 8.3) allow the FESC rates to come from measurement,
    simulation or a special-purpose model as well as from a queueing solve;
    this is that entry point. A wrong-sized or non-finite table is refused
    rather than padded, since every beta_r(n) downstream reads it as a service
    rate. Port of the local function in MATLAB aggregateFES.m.
    """
    cutoffs = np.asarray(cutoffs, dtype=int).ravel()
    table_size = int(np.prod(cutoffs + 1))
    if not isinstance(tab, (list, tuple)) or len(tab) != K:
        raise LineInputError(
            "options.throughputTable must be a cell array with one vector per "
            "class (%d)." % K, error_id='LINE:input:Option')
    scaling_table = []
    for r in range(K):
        v = np.asarray(tab[r], dtype=float).ravel().copy()
        if v.size != table_size:
            raise LineInputError(
                "options.throughputTable{%d} has %d entries; the cutoffs %s need "
                "prod(cutoffs+1) = %d, indexed by ljd_linearize."
                % (r + 1, v.size, np.array2string(cutoffs), table_size),
                error_id='LINE:input:Option')
        if np.any(~np.isfinite(v)) or np.any(v < 0):
            raise LineInputError(
                "options.throughputTable{%d} must hold finite non-negative "
                "throughputs." % (r + 1), error_id='LINE:input:Option')
        # a class with no job in the subnetwork has no throughput there,
        # whatever the measurement recorded
        for idx in range(1, table_size + 1):
            if _ljd_delinearize(idx, cutoffs)[r] == 0:
                v[idx - 1] = 0.0
        scaling_table.append(v)
    return scaling_table


def _fes_solved_tables(model, subset_indices, Pk, visits, cutoffs, solver,
                       solver_options, verbose):
    """FES rates from a non-product-form solve of the subnetwork.

    The subset is rebuilt as a closed Network with its original stations (so a
    priority or a non-exponential FCFS station keeps the behaviour that breaks
    product form) and the stochastic-complement routing, and solved once per
    population state. The rate is reported per unit visit with the
    normalisation fes_build_isolated applies to the demands (visits relative to
    the first subset station), so it is interchangeable with the 'mva' table
    and the Norton escape factor applies to it unchanged.

    Returns (scaling_table, Qtab, Utab), the last two lists over the 0-based
    linearized population state of (M_sub x K) arrays.
    """
    from ... import SolverCTMC, SolverSSA, SolverJMT, SolverLDES

    cutoffs = np.asarray(cutoffs, dtype=int).ravel()
    K = len(cutoffs)
    M_sub = len(subset_indices)
    table_size = int(np.prod(cutoffs + 1))
    visits = np.asarray(visits, dtype=float)
    vnorm = visits.copy()
    for k in range(K):
        if visits[0, k] > 0:
            vnorm[:, k] = visits[:, k] / visits[0, k]
    scaling_table = [np.zeros(table_size) for _ in range(K)]
    Qtab = [np.zeros((M_sub, K)) for _ in range(table_size)]
    Utab = [np.zeros((M_sub, K)) for _ in range(table_size)]
    solver_cls = {'ctmc': SolverCTMC, 'ssa': SolverSSA,
                  'jmt': SolverJMT, 'ldes': SolverLDES}[solver]
    for idx0 in range(table_size):
        nvec = _ljd_delinearize(idx0 + 1, cutoffs)
        if nvec.sum() == 0:
            continue  # an empty subnetwork holds nothing and serves nothing
        iso = _fes_isolated_network(model, subset_indices, Pk, visits, nvec)
        avg = solver_cls(iso, **solver_options).getAvg()
        Q, U, T = (np.array(avg[0], dtype=float), np.array(avg[1], dtype=float),
                   np.array(avg[3], dtype=float))
        Q = np.atleast_2d(Q).reshape(M_sub, K)
        U = np.atleast_2d(U).reshape(M_sub, K)
        T = np.atleast_2d(T).reshape(M_sub, K)
        Q[~np.isfinite(Q)] = 0.0
        U[~np.isfinite(U)] = 0.0
        T[~np.isfinite(T)] = 0.0
        Qtab[idx0] = Q
        Utab[idx0] = U
        for k in range(K):
            if nvec[k] > 0 and np.sum(vnorm[:, k]) > 0:
                scaling_table[k][idx0] = np.sum(T[:, k]) / np.sum(vnorm[:, k])
        if verbose:
            print("FES %s solve at population %s: X = %s"
                  % (solver, nvec, [scaling_table[k][idx0] for k in range(K)]))
    return scaling_table, Qtab, Utab


def _fes_isolated_network(model, subset_indices, Pk, visits, nvec):
    """The subset as a closed Network holding population nvec.

    Every class is kept (a class with no job here has population zero), so
    class indices, and with them any class- or joint-dependent rate handle,
    carry over unchanged. A station feature that is not copied here is refused,
    not dropped: dropping it would give the FES the rates of a different
    subnetwork.
    """
    from ...lang.network import Network
    from ...lang.nodes import Queue, Delay
    from ...lang.classes import ClosedClass
    from ...distributions.continuous import Disabled

    stations = model.get_stations()
    classes = model.get_classes()
    K = len(classes)
    M_sub = len(subset_indices)
    iso = Network(f"{model.name}_FESsub")
    nodes = []
    for a in range(M_sub):
        st = stations[int(subset_indices[a])]
        _fes_check_copyable(st, classes)
        if isinstance(st, Delay):
            nodes.append(Delay(iso, st.name))
        elif isinstance(st, Queue):
            node = Queue(iso, st.name, st.get_sched_strategy())
            nservers = st.getNumberOfServers()
            if not np.isinf(nservers):
                node.set_number_of_servers(nservers)
            cap = st.get_capacity()
            if cap is not None and np.isfinite(cap):
                node.set_capacity(cap)
            nodes.append(node)
        else:
            raise LineUnsupportedValueError(
                f"Unsupported station type {type(st).__name__}.",
                error_id='LINE:unsupported:Node')
    iso_classes = []
    for k in range(K):
        ref = int(np.argmax(visits[:, k]))
        iso_classes.append(ClosedClass(iso, classes[k].name, int(nvec[k]),
                                       nodes[ref], classes[k].priority))
    for a in range(M_sub):
        st = stations[int(subset_indices[a])]
        for k in range(K):
            dist = st.get_service(classes[k])
            if dist is None or isinstance(dist, Disabled):
                nodes[a].set_service(iso_classes[k], Disabled())
            elif isinstance(st, Delay):
                nodes[a].set_service(iso_classes[k], dist)
            else:
                w = st._sched_param.get(classes[k])
                if w is None or not np.isscalar(w) or not w > 0:
                    w = 1.0
                nodes[a].set_service(iso_classes[k], dist, w)
        lld = st.get_load_dependence()
        if lld is not None and np.size(lld) > 0:
            nodes[a].set_limited_load_dependence(lld)
        lcd = st.get_class_dependence()
        if lcd is not None:
            nodes[a].set_class_dependence(lcd, st.get_class_dependence_peak())
        ljd = st.get_joint_dependence()
        if ljd is not None:
            nodes[a].set_joint_dependence(ljd, st.get_joint_dependence_peak())
    P = iso.init_routing_matrix()
    for k in range(K):
        P.set(iso_classes[k], iso_classes[k], np.asarray(Pk[k], dtype=float))
    iso.link(P)
    return iso


def _fes_check_copyable(st, classes):
    """Refuse a station whose behaviour the isolated rebuild would not reproduce."""
    bad = ''
    if getattr(st.get_sched_strategy(), 'name', None) == 'POLLING':
        bad = 'polling'
    elif getattr(st, '_svc_rate_fun', None) is not None:
        bad = 'a pass-and-swap service rate function'
    elif st.is_heterogeneous():
        bad = 'heterogeneous servers'
    elif st.has_server_parallelism():
        bad = 'server parallelism'
    elif st.has_immediate_feedback():
        bad = 'immediate feedback'
    elif st.has_breakdown():
        bad = 'breakdowns'
    else:
        for jc in classes:
            if st.has_patience(jc) or st.has_balking(jc) or st.has_retrial(jc):
                bad = 'impatience, balking or retrial'
            elif st.get_setup_time(jc) is not None:
                bad = 'setup times'
            if bad:
                break
    if bad:
        raise LineUnsupportedValueError(
            "Station %s has %s, which the isolated subnetwork rebuilt for "
            "options.solver does not carry; aggregate it with a measured "
            "options.throughputTable instead." % (st.name, bad),
            error_id='LINE:unsupported:Structure')


def fes_validate(sn, subsetIndices=None):
    """
    Validate inputs for FES aggregation.

    Port of matlab/src/api/fes/fes_validate.m. Checks that ``sn`` is a network
    structure with the required fields, that ``subsetIndices`` is a non-empty
    numeric array of distinct valid (0-based) station indices forming a proper
    subset of a closed network, and that every station is a Queue or a Delay.

    Args:
        sn: Network structure (NetworkStruct)
        subsetIndices: 0-based station indices to aggregate

    Returns:
        Tuple (isValid, errorMsg): isValid is True when the inputs are valid,
        otherwise errorMsg says why.
    """
    from ...lang.base import NodeType
    from ..sn.predicates import sn_is_open_model

    isValid = False
    errorMsg = ''

    if sn is None or isinstance(sn, (int, float, str, list, tuple, np.ndarray)):
        errorMsg = 'First argument must be a network structure (sn).'
        return isValid, errorMsg

    requiredFields = ['nstations', 'nclasses', 'njobs', 'nodetype', 'stationToNode']
    for fld in requiredFields:
        if not hasattr(sn, fld) or getattr(sn, fld) is None:
            errorMsg = f'Network structure missing required field: {fld}'
            return isValid, errorMsg

    if subsetIndices is None or isinstance(subsetIndices, (str, dict)):
        errorMsg = 'Station subset must be a numeric array of station indices.'
        return isValid, errorMsg
    try:
        subset = np.asarray(subsetIndices, dtype=float).ravel()
    except (TypeError, ValueError):
        errorMsg = 'Station subset must be a numeric array of station indices.'
        return isValid, errorMsg

    if subset.size == 0:
        errorMsg = 'Station subset cannot be empty.'
        return isValid, errorMsg

    if sn_is_open_model(sn):
        errorMsg = 'FES aggregation only applies to closed queueing networks. Model contains open classes.'
        return isValid, errorMsg

    M = int(sn.nstations)

    if subset.size >= M:
        errorMsg = 'Cannot aggregate all stations. The subset must be a proper subset of the network.'
        return isValid, errorMsg

    for stationIdx in subset:
        if stationIdx < 0 or stationIdx > M - 1 or stationIdx != np.floor(stationIdx):
            errorMsg = (f'Station index {stationIdx:g} is invalid. '
                        f'Must be an integer between 0 and {M - 1}.')
            return isValid, errorMsg

        nodeIdx = int(np.asarray(sn.stationToNode).ravel()[int(stationIdx)])
        nodeType = sn.nodetype[nodeIdx]

        if nodeType != NodeType.QUEUE and nodeType != NodeType.DELAY:
            errorMsg = (f'Station {int(stationIdx)} has type {NodeType.toText(nodeType)}. '
                        f'FES aggregation only supports Queue and Delay stations.')
            return isValid, errorMsg

    if len(np.unique(subset)) != subset.size:
        errorMsg = 'Station subset contains duplicate stations.'
        return isValid, errorMsg

    isValid = True
    return isValid, errorMsg


def fes_compute_throughputs(L, mi, isDelay, cutoffs, options=None):
    """
    Compute the throughput table of the isolated subnetwork for all population
    states, by BFS enumeration from the zero population.

    Port of matlab/src/api/fes/fes_compute_throughputs.m.

    Args:
        L: Service demands of the isolated subnetwork (M_sub x K)
        mi: Number of servers per station (M_sub,), inf for Delay
        isDelay: Boolean flags (M_sub,) marking Delay stations
        cutoffs: Per-class population cutoffs (K,)
        options: optional dict; key 'verbose' (default False)

    Returns:
        scalingTable: list of K arrays, scalingTable[k][idx-1] = X_k(nvec) with
        idx = ljd_linearize(nvec, cutoffs) (1-based, as in MATLAB).
    """
    from ..pfqn.ljd import ljd_linearize
    from ..pfqn.mvald import pfqn_mvams

    if options is None:
        options = {}
    verbose = bool(options.get('verbose', False)) if isinstance(options, dict) \
        else bool(getattr(options, 'verbose', False))

    L = np.atleast_2d(np.asarray(L, dtype=float))
    mi = np.asarray(mi, dtype=float).ravel()
    isDelay = np.asarray(isDelay, dtype=bool).ravel()
    cutoffs = np.asarray(cutoffs, dtype=int).ravel()
    M_sub, K = L.shape

    queueIdx = np.where(~isDelay)[0]
    delayIdx = np.where(isDelay)[0]
    M_queue = len(queueIdx)

    if M_queue > 0:
        L_queue = L[queueIdx, :]
        mi_queue = mi[queueIdx]
    else:
        L_queue = np.zeros((0, K))
        mi_queue = np.zeros(0)

    if delayIdx.size > 0:
        Z = np.sum(L[delayIdx, :], axis=0)
    else:
        Z = np.zeros(K)

    tableSize = int(np.prod(cutoffs + 1))

    scalingTable = [np.zeros(tableSize) for _ in range(K)]

    if verbose:
        print(f'Computing FES throughputs for {tableSize} states '
              f'({M_queue} Queue, {len(delayIdx)} Delay stations)...')

    stateQueue = deque([np.zeros(K, dtype=int)])
    visited = np.zeros(tableSize, dtype=bool)
    nStates = 0

    while stateQueue:
        nvec = stateQueue.popleft()

        idx = int(ljd_linearize(nvec, cutoffs)) - 1  # ljd_linearize is 1-based
        if visited[idx]:
            continue
        visited[idx] = True
        nStates += 1

        totalPop = int(np.sum(nvec))

        if totalPop == 0:
            for k in range(K):
                scalingTable[k][idx] = 0.0
        else:
            # A solver failure is NOT caught: an FES table silently filled with
            # zeros is a wrong aggregate, not a degraded one.
            if M_queue > 0:
                XN = pfqn_mvams(np.zeros(K), L_queue, nvec.astype(float), Z,
                                np.ones(M_queue), mi_queue)[0]
                XN = np.asarray(XN, dtype=float).ravel()
            else:
                XN = np.zeros(K)
                for k in range(K):
                    if nvec[k] > 0 and Z[k] > 0:
                        XN[k] = nvec[k] / Z[k]

            for k in range(K):
                if nvec[k] > 0:
                    scalingTable[k][idx] = XN[k]
                else:
                    scalingTable[k][idx] = 0.0

        for k in range(K):
            if nvec[k] < cutoffs[k]:
                newState = nvec.copy()
                newState[k] += 1
                newIdx = int(ljd_linearize(newState, cutoffs)) - 1
                if not visited[newIdx]:
                    stateQueue.append(newState)

    if verbose:
        print(f'Computed throughputs for {nStates} states.')

    return scalingTable


def fes_build_isolated(sn, subsetIndices, stochCompS):
    """
    Build the data of the isolated subnetwork of a station subset.

    Port of matlab/src/api/fes/fes_build_isolated.m. Per-class visit ratios
    are the stationary distributions of the per-class routing matrices read
    off the stochastic complement ``stochCompS`` of the subset; demands are
    visits times service times, normalised by the visits of the first station
    of the subset.

    Args:
        sn: Network structure (NetworkStruct)
        subsetIndices: 0-based station indices of the subset (M_sub,)
        stochCompS: stochastic complement of sn.rt on the subset rows/columns
            ((M_sub*K) x (M_sub*K)), ordered station-major, class-minor

    Returns:
        Tuple (L, mi, visits, isDelay, Pk): demands (M_sub x K), servers
        (M_sub,) with inf for Delay, visit ratios (M_sub x K), Delay flags
        (M_sub,), and the list over classes of the row-stochastic
        (M_sub x M_sub) routing matrices of the isolated subnetwork.
    """
    from ...lang.base import NodeType
    from ...constants import GlobalConstants

    FineTol = GlobalConstants.FineTol
    subsetIndices = np.asarray(subsetIndices, dtype=int).ravel()
    stochCompS = np.atleast_2d(np.asarray(stochCompS, dtype=float))
    K = int(sn.nclasses)
    M_sub = len(subsetIndices)
    rates = np.asarray(sn.rates, dtype=float)
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    stationToNode = np.asarray(sn.stationToNode).ravel()

    L = np.zeros((M_sub, K))
    mi = np.zeros(M_sub)
    isDelay = np.zeros(M_sub, dtype=bool)

    for i in range(M_sub):
        origIdx = int(subsetIndices[i])
        nodeIdx = int(stationToNode[origIdx])
        nodeType = sn.nodetype[nodeIdx]

        if nodeType == NodeType.DELAY:
            isDelay[i] = True
            mi[i] = np.inf
        else:
            isDelay[i] = False
            mi[i] = nservers[origIdx]
            if np.isnan(mi[i]) or mi[i] < 1:
                mi[i] = 1.0

    visits = np.zeros((M_sub, K))
    Pk = []

    for k in range(K):
        P_k = np.zeros((M_sub, M_sub))
        for i in range(M_sub):
            rowIdx = i * K + k
            for j in range(M_sub):
                colIdx = j * K + k
                if rowIdx < stochCompS.shape[0] and colIdx < stochCompS.shape[1]:
                    P_k[i, j] = stochCompS[rowIdx, colIdx]

        for i in range(M_sub):
            rowSum = np.sum(P_k[i, :])
            if rowSum > FineTol and abs(rowSum - 1) > FineTol:
                P_k[i, :] = P_k[i, :] / rowSum
            elif rowSum < FineTol:
                P_k[i, i] = 1.0

        I = np.eye(M_sub)
        e = np.ones((M_sub, 1))
        A = I - P_k.T + (e @ e.T) / M_sub

        if np.linalg.matrix_rank(A) == M_sub:
            pi_k = np.linalg.solve(A, e / M_sub).ravel()
        else:
            pi_k = np.ones(M_sub) / M_sub

        pi_k = np.maximum(pi_k, 0)
        if np.sum(pi_k) > 0:
            pi_k = pi_k / np.sum(pi_k)
        else:
            pi_k = np.ones(M_sub) / M_sub

        visits[:, k] = pi_k
        Pk.append(P_k)

    for i in range(M_sub):
        origIdx = int(subsetIndices[i])
        for k in range(K):
            rate = rates[origIdx, k]
            if np.isnan(rate) or rate <= 0 or np.isinf(rate):
                L[i, k] = 0.0
            else:
                serviceTime = 1.0 / rate
                L[i, k] = visits[i, k] * serviceTime

    for k in range(K):
        if visits[0, k] > 0:
            L[:, k] = L[:, k] / visits[0, k]

    return L, mi, visits, isDelay, Pk


from .map_fes import (
    fes_map_levels,
    fes_map_interdeparture,
    fes_map_euler,
    fes_map_moments,
    fes_map_grid,
    fes_map_interp,
    fes_map_aggregate,
    fes_map_solve,
    fes_map_deaggregate,
)

__all__ = [
    'FesResult',
    'fes_map_levels',
    'fes_map_interdeparture',
    'fes_map_euler',
    'fes_map_moments',
    'fes_map_grid',
    'fes_map_interp',
    'fes_map_aggregate',
    'fes_map_solve',
    'fes_map_deaggregate',
    'fes_aggregate',
    'fes_aggregate_with_options',
    'fes_validate',
    'fes_compute_throughputs',
    'fes_build_isolated',
]


def fes_compute_metrics(isolated_model, cutoffs, K):
    """Per-station metrics of the ISOLATED subnetwork at every population state.

    The companion of :func:`_compute_throughputs`. That function returns the
    aggregate throughput X(n) that becomes the flow-equivalent server's rate,
    which is all the REDUCED model needs; it is not enough to report the
    COLLAPSED stations' own metrics. Those are recovered by conditioning on the
    FES population,

        E[Q_i] = sum_n P(N_fes = n) * Q_i(n),

    the Chandy-Herzog-Woo hierarchical decomposition, which is EXACT when the
    subnetwork is product-form. This supplies the Q_i(n) and U_i(n) the sum is
    taken over, indexed by ljd_linearize exactly as the throughput table is.
    Throughput needs no table: flow is fixed by the ROUTING, so the caller
    derives it from the original model's visit ratios.

    Args:
        isolated_model: the isolated subnetwork Network built by the transform
        cutoffs: per-class population cutoffs
        K: number of classes

    Returns:
        (Qtable, Utable): lists indexed by the 0-based linearized population
        state, each entry an (M_sub x K) array over the subnetwork's stations
        in their own order.

    References:
        MATLAB: matlab/src/api/fes/fes_compute_metrics.m
    """
    import numpy as _np

    from ..pfqn.ljd import ljd_linearize
    from ..pfqn.mvald import pfqn_mvams
    from ...lang.base import SchedStrategy

    cutoffs = _np.asarray(cutoffs, dtype=int).flatten()
    table_size = int(_np.prod(cutoffs + 1))

    iso_sn = isolated_model.get_struct()
    iso_rates = _np.asarray(iso_sn.rates)
    iso_nservers = _np.asarray(iso_sn.nservers).flatten()
    M_sub = iso_sn.nstations

    delay_indices, queue_indices = [], []
    for i in range(M_sub):
        if iso_sn.sched.get(i) == SchedStrategy.INF or _np.isinf(iso_nservers[i]):
            delay_indices.append(i)
        else:
            queue_indices.append(i)

    iso_visits = _np.zeros((iso_sn.nstateful, K))
    if getattr(iso_sn, 'visits', None) is not None:
        for c in range(len(iso_sn.visits)):
            if iso_sn.visits[c] is not None:
                v = _np.asarray(iso_sn.visits[c])
                iso_visits[:v.shape[0], :v.shape[1]] += v

    def _demand(i, k):
        isf = int(iso_sn.stationToStateful[i])
        rate = iso_rates[i, k]
        visit = iso_visits[isf, k] if isf < iso_visits.shape[0] else 0.0
        if rate > 0 and not _np.isnan(rate) and visit > 0:
            return visit / rate
        return 0.0

    L = _np.array([[_demand(i, k) for k in range(K)] for i in queue_indices]) \
        if queue_indices else _np.zeros((0, K))
    mi = _np.array([iso_nservers[i] for i in queue_indices]) if queue_indices else _np.zeros(0)
    Z = _np.zeros(K)
    for i in delay_indices:
        for k in range(K):
            Z[k] += _demand(i, k)

    Qtable = [_np.zeros((M_sub, K)) for _ in range(table_size)]
    Utable = [_np.zeros((M_sub, K)) for _ in range(table_size)]

    for idx0 in range(table_size):
        nvec = _ljd_delinearize(idx0 + 1, cutoffs)
        if nvec.sum() == 0:
            continue  # an empty subnetwork holds nothing and serves nothing
        # `mi` is the additive C=L*(mi+Qarv) term of pfqn_mva, not a server
        # count: multiservers go through pfqn_mvams. Its UN is the per-class
        # (M x R) utilization on every branch (since 2026-12-05 the closed
        # multiserver branch returns X(r)*D(i,r)/c(i) too), but it is not read
        # here -- utilization is recomputed analytically as U=X*L/S,
        # the [0,1] convention LINE uses at every queueing station whatever its
        # multiplicity. See _kb/03-api-layer.md (pfqn_mva: mi is not S).
        XN, QN, _UN, _CN, _lG = pfqn_mvams(
            _np.zeros(K), L, nvec.astype(float), Z,
            _np.ones(L.shape[0]), mi)
        Q = _np.zeros((M_sub, K))
        U = _np.zeros((M_sub, K))
        QN = _np.atleast_2d(_np.asarray(QN))
        XN_row = _np.asarray(XN).flatten()
        for a, i in enumerate(queue_indices):
            if a < QN.shape[0]:
                Q[i, :QN.shape[1]] = QN[a, :]
            srv = max(1.0, float(mi[a])) if a < len(mi) else 1.0
            U[i, :] = XN_row[:K] * L[a, :] / srv
        # A Delay holds X_k * Z_i(k) jobs by Little's law on a station with no
        # queueing, and its INF "utilization" is that same population.
        XN_flat = _np.asarray(XN).flatten()
        for i in delay_indices:
            for k in range(K):
                Q[i, k] = XN_flat[k] * _demand(i, k) if k < len(XN_flat) else 0.0
                U[i, k] = Q[i, k]
        Qtable[idx0] = Q
        Utable[idx0] = U

    return Qtable, Utable


def _ljd_delinearize(idx, cutoffs):
    """Inverse of ljd_linearize: the population vector behind a linear index.

    The forward map is a mixed-radix numeral with class k in radix (Nk+1), so
    the inverse is the digit-by-digit division that reads it back.
    """
    import numpy as _np

    cutoffs = _np.asarray(cutoffs, dtype=int).flatten()
    nvec = _np.zeros(len(cutoffs), dtype=int)
    rem = int(idx) - 1
    for k in range(len(cutoffs)):
        radix = int(cutoffs[k]) + 1
        nvec[k] = rem % radix
        rem //= radix
    return nvec

"""
SN utility functions.

Native Python implementations of network structure utility functions
for printing, debugging, and data conversion.

Port from:
    - matlab/src/api/sn/sn_print.m
    - matlab/src/api/sn/sn_print_routing_matrix.m
    - matlab/src/api/sn/sn_refresh_process_fields.m
    - matlab/src/api/sn/sn_is_phasetype.m
    - matlab/src/api/sn/sn_rtnodes_to_rtorig.m
"""

import numpy as np
from typing import Optional, Dict, Any, Tuple, List
import sys

from .network_struct import NetworkStruct, NodeType, RoutingStrategy



def sn_is_phasetype(proc, pie=None) -> bool:
    """Test whether a process representation admits a phase-type reading.

    A representation is Markovian when D0 has nonnegative off-diagonal entries,
    every D_k with k >= 1 is nonnegative, and the entry vector pie is
    nonnegative. Exactly under those conditions do ``sn.mu``, ``sn.phi`` and
    ``sn.pie`` carry their probabilistic reading (``mu_i = -D0(i,i)`` is a rate,
    ``phi_i`` a completion probability, ``pie`` a distribution over phases),
    which is what the CTMC state space, SSA and the fluid ODEs consume.

    A matrix-exponential (ME) or rational (RAP) process fails the test: its
    moments, transforms and aggregated stationary measures remain exact, but the
    per-phase quantities are signed. See ``_kb/04-networkstruct.md``.

    An entry that is empty, holds scalar distribution parameters, or carries a
    NaN describes a disabled or not-yet-Markovian process; there is no phase
    decomposition to invalidate, so it passes.

    Mirrors ``matlab/src/api/sn/sn_is_phasetype.m`` and
    ``jline.api.sn.SnIsPhaseType``.

    Args:
        proc: Process representation, a sequence [D0, D1, ...].
        pie: Optional entry vector to test for nonnegativity.

    Returns:
        True when the representation is Markovian.
    """
    tol = 1e-14

    if proc is None or not isinstance(proc, (list, tuple)) or len(proc) < 2:
        return True

    D0 = np.asarray(proc[0], dtype=float) if proc[0] is not None else None
    if D0 is None or D0.size == 0 or np.isnan(D0).any():
        return True
    if D0.ndim != 2 or D0.shape[0] != D0.shape[1]:
        return True

    # Off-diagonal entries of D0 are transition rates between phases.
    offdiag = D0 - np.diag(np.diag(D0))
    if (offdiag < -tol).any():
        return False

    # D1 and any further D_k are jump matrices and must be nonnegative.
    for Dk in proc[1:]:
        if Dk is None:
            continue
        Dk = np.asarray(Dk, dtype=float)
        if Dk.size == 0 or np.isnan(Dk).any():
            continue
        if (Dk < -tol).any():
            return False

    if pie is not None:
        pie = np.asarray(pie, dtype=float)
        if pie.size > 0 and not np.isnan(pie).any() and (pie < -tol).any():
            return False

    return True


def sn_print(sn: NetworkStruct, file=None) -> None:
    """
    Print comprehensive information about a NetworkStruct object.

    Displays all fields, matrices, lists, and maps in a formatted
    manner useful for debugging and inspection of network structures. The
    fields and their order follow MATLAB sn_print.m.

    Args:
        sn: Network structure to inspect
        file: Output file (default: sys.stdout)

    References:
        MATLAB: matlab/src/api/sn/sn_print.m
    """
    if file is None:
        file = sys.stdout

    def p(s):
        print(s, file=file)

    def fmt_scalar(x):
        try:
            xf = float(x)
        except (TypeError, ValueError):
            return str(x)
        if np.isfinite(xf) and xf == int(xf):
            return str(int(round(xf)))
        return '%g' % xf

    def format_matrix(m):
        """Format a matrix for compact display (MATLAB printMatrixCompact)."""
        if m is None:
            return '[]'
        if isinstance(m, np.ndarray):
            if m.size == 0:
                return '[]'
            if m.ndim <= 1:
                return '[' + ' '.join(fmt_scalar(x) for x in m.ravel()) + ']'
            rows = []
            for i in range(m.shape[0]):
                rows.append(' '.join(fmt_scalar(x) for x in m[i, :]))
            return '[' + '; '.join(rows) + ']'
        if isinstance(m, (list, tuple)):
            return format_matrix(np.asarray(m))
        return str(m)

    def print_matrix(name, m):
        """MATLAB printMatrix: [] when empty, null when all NaN."""
        if m is None:
            p(f'{name}: []')
            return
        if isinstance(m, (list, tuple)) and len(m) == 0:
            p(f'{name}: []')
            return
        try:
            arr = np.asarray(m, dtype=float)
        except (TypeError, ValueError):
            p(f'{name}: {m}')
            return
        if arr.size == 0:
            p(f'{name}: []')
        elif np.all(np.isnan(arr)):
            p(f'{name}: null')
        else:
            p(f'{name}: {format_matrix(arr)}')

    def format_value(value):
        """MATLAB printValue for the python struct contents."""
        if value is None:
            return 'null'
        if isinstance(value, (bool, np.bool_)):
            return 'true' if value else 'false'
        if isinstance(value, str):
            return f'"{value}"'
        if isinstance(value, (int, float, np.integer, np.floating)):
            return fmt_scalar(value)
        if isinstance(value, np.ndarray):
            if value.size == 0:
                return 'null'
            if value.size > 1 or value.ndim > 1:
                if value.dtype == object:
                    return '[' + ', '.join(format_value(v) for v in value.ravel()) + ']'
                return format_matrix(value)
            return fmt_scalar(value.ravel()[0])
        if hasattr(value, 'value') and hasattr(value, 'name') and not isinstance(value, dict):
            return str(value.name)  # enum member
        if isinstance(value, dict):
            if len(value) == 0:
                return '{}'
            return '{' + ', '.join(f'{format_key(k)}: {format_value(v)}' for k, v in value.items()) + '}'
        if isinstance(value, (list, tuple)):
            if len(value) == 0:
                return 'null'
            if any(isinstance(v, (list, tuple)) for v in value):
                return '{' + ', '.join(f'[{i}]: {format_value(v)}' for i, v in enumerate(value)) + '}'
            return '[' + ', '.join(format_value(v) for v in value) + ']'
        if callable(value):
            return getattr(value, '__name__', 'function')
        if hasattr(value, '__dataclass_fields__'):
            return '{' + ', '.join(f'"{k}": {format_value(getattr(value, k))}'
                                   for k in value.__dataclass_fields__) + '}'
        if hasattr(value, '__dict__') and value.__dict__:
            return '{' + ', '.join(f'"{k}": {format_value(v)}' for k, v in vars(value).items()) + '}'
        return str(value)

    def format_key(k):
        if isinstance(k, (int, np.integer)):
            return str(int(k))
        if isinstance(k, tuple):
            return '"' + ','.join(str(x) for x in k) + '"'
        return f'"{k}"'

    def print_map_if_exists(name):
        """MATLAB printMapIfExists: a dict/list prints as a map, else as a matrix."""
        if not hasattr(sn, name):
            return
        value = getattr(sn, name)
        if value is None:
            p(f'{name}: null')
        elif isinstance(value, dict):
            if len(value) == 0:
                p(f'{name}: {{}}')
            else:
                p(f'{name}: ' + '{' + ', '.join(f'{format_key(k)}: {format_value(v)}' for k, v in value.items()) + '}')
        elif isinstance(value, (list, tuple)):
            if len(value) == 0:
                p(f'{name}: {{}}')
            elif len(value) == 1 and isinstance(value[0], np.ndarray):
                p(f'{name}: {format_matrix(value[0])}')
            else:
                p(f'{name}: ' + '{' + ', '.join(f'{i}: {format_value(v)}' for i, v in enumerate(value)) + '}')
        elif isinstance(value, np.ndarray) and value.dtype == object:
            p(f'{name}: {format_value(value)}')
        else:
            print_matrix(name, value)

    # Basic integer fields
    p(f'nstations: {sn.nstations}')
    p(f'nstateful: {sn.nstateful}')
    p(f'nnodes: {sn.nnodes}')
    p(f'nclasses: {sn.nclasses}')
    p(f'nclosedjobs: {sn.nclosedjobs}')
    p(f'nchains: {sn.nchains}')

    # Matrix fields (MATLAB order)
    print_matrix('refstat', sn.refstat)
    print_matrix('njobs', sn.njobs)
    print_matrix('nservers', sn.nservers)
    print_matrix('connmatrix', sn.connmatrix)
    print_matrix('scv', sn.scv)
    print_matrix('isstation', sn.isstation)
    print_matrix('isstateful', sn.isstateful)
    print_matrix('isstatedep', sn.isstatedep)
    print_matrix('nodeToStateful', sn.nodeToStateful)
    print_matrix('nodeToStation', sn.nodeToStation)
    print_matrix('stationToNode', sn.stationToNode)
    print_matrix('stationToStateful', sn.stationToStateful)
    print_matrix('statefulToStation', sn.statefulToStation)
    print_matrix('statefulToNode', sn.statefulToNode)
    print_matrix('rates', sn.rates)
    print_matrix('classprio', sn.classprio)
    print_matrix('phases', sn.phases)
    print_matrix('phasessz', sn.phasessz)
    print_matrix('phaseshift', sn.phaseshift)
    print_matrix('schedparam', sn.schedparam)
    print_matrix('chains', sn.chains)
    print_matrix('rt', sn.rt)
    print_matrix('nvars', sn.nvars)
    print_matrix('rtnodes', sn.rtnodes)
    print_matrix('csmask', sn.csmask)
    print_matrix('isslc', sn.isslc)
    print_matrix('cap', sn.cap)
    print_matrix('classcap', sn.classcap)
    print_matrix('refclass', sn.refclass)
    print_matrix('lldscaling', sn.lldscaling)
    print_matrix('fj', sn.fj)

    # Node type list
    if sn.nodetype is None or len(sn.nodetype) == 0:
        p('nodetype: []')
    else:
        nodetype_names = [NodeType.toText(nt) for nt in sn.nodetype]
        p(f'nodetype: [{", ".join(nodetype_names)}]')

    # Class names
    if sn.classnames is not None:
        if isinstance(sn.classnames, (list, tuple)):
            classnames_str = ', '.join(f'"{n}"' for n in sn.classnames)
            p(f'classnames: [{classnames_str}]')
        else:
            p(f'classnames: ["{sn.classnames}"]')

    # Node names
    if sn.nodenames is not None:
        if isinstance(sn.nodenames, (list, tuple)):
            nodenames_str = ', '.join(f'"{n}"' for n in sn.nodenames)
            p(f'nodenames: [{nodenames_str}]')
        else:
            p(f'nodenames: ["{sn.nodenames}"]')

    # Map-like fields (MATLAB printMapIfExists order)
    for name in ('rtorig', 'state', 'stateprior', 'space', 'routing', 'procid',
                 'mu', 'phi', 'proc', 'pie', 'sched', 'inchain', 'visits',
                 'nodevisits', 'droprule', 'nodeparam', 'sync', 'gsync',
                 'cdscaling', 'jdscaling'):
        print_map_if_exists(name)


def sn_print_routing_matrix(
    sn: NetworkStruct,
    onlyclass: Optional[Any] = None,
    file=None
) -> None:
    """
    Print the routing matrix of the network.

    Displays the routing probabilities between nodes and classes
    in a human-readable format.

    Args:
        sn: Network structure
        onlyclass: Optional filter for a specific class (object with 'name' attribute)
        file: Output file (default: sys.stdout)

    References:
        MATLAB: matlab/src/api/sn/sn_print_routing_matrix.m
    """
    if file is None:
        file = sys.stdout

    node_names = sn.nodenames if sn.nodenames else [f'Node{i}' for i in range(sn.nnodes)]
    classnames = sn.classnames if sn.classnames else [f'Class{i}' for i in range(sn.nclasses)]
    rtnodes = sn.rtnodes
    nnodes = sn.nnodes
    nclasses = sn.nclasses

    if rtnodes is None:
        print("No routing matrix available.", file=file)
        return

    for i in range(nnodes):
        for r in range(nclasses):
            for j in range(nnodes):
                for s in range(nclasses):
                    rt_idx_src = i * nclasses + r
                    rt_idx_dst = j * nclasses + s

                    if rt_idx_src < rtnodes.shape[0] and rt_idx_dst < rtnodes.shape[1]:
                        prob = rtnodes[rt_idx_src, rt_idx_dst]
                        if prob > 0:
                            # Skip sinks
                            if sn.nodetype is not None and i < len(sn.nodetype) and sn.nodetype[i] == NodeType.SINK:
                                continue

                            # Check for Cache (state-dependent)
                            if sn.nodetype is not None and i < len(sn.nodetype) and sn.nodetype[i] == NodeType.CACHE:
                                pr_str = 'state-dependent'
                            elif sn.routing is not None and i < sn.routing.shape[0] and r < sn.routing.shape[1]:
                                if sn.routing[i, r] == RoutingStrategy.DISABLED:
                                    continue
                                pr_str = f'{prob:.6f}'
                            else:
                                pr_str = f'{prob:.6f}'

                            # Apply class filter if specified
                            if onlyclass is None:
                                print(f'{node_names[i]} [{classnames[r]}] => {node_names[j]} [{classnames[s]}] : Pr={pr_str}', file=file)
                            else:
                                class_name = getattr(onlyclass, 'name', str(onlyclass))
                                if classnames[r].lower() == class_name.lower() or classnames[s].lower() == class_name.lower():
                                    print(f'{node_names[i]} [{classnames[r]}] => {node_names[j]} [{classnames[s]}] : Pr={pr_str}', file=file)


def _set_nested(container, ist, r, value, nstations, nclasses):
    """Store value at [ist][r] of a station -> class container (dict or list)."""
    if container is None:
        container = {}
    if isinstance(container, dict):
        if ist not in container or container[ist] is None:
            container[ist] = {}
        container[ist][r] = value
    else:
        while len(container) <= ist:
            container.append([None] * nclasses)
        if container[ist] is None:
            container[ist] = [None] * nclasses
        while len(container[ist]) <= r:
            container[ist].append(None)
        container[ist][r] = value
    return container


def sn_refresh_process_fields(
    sn: NetworkStruct,
    station_idx: int,
    class_idx: int
) -> NetworkStruct:
    """
    Refresh the process fields of a (station, class) pair from its rate and SCV.

    Rebuilds the service process of the pair as a MAP matching the mean 1/rate
    and the SCV: Exponential (SCV = 1), Erlang with ceil(1/SCV) phases
    (SCV < 1) or the two-phase hyperexponential of map_hyperexp (SCV > 1,
    falling back to Exponential when the fit is infeasible), and updates proc,
    procid, phases, phasessz, phaseshift, mu, phi and pie accordingly.

    Args:
        sn: NetworkStruct object
        station_idx: Station index (0-based)
        class_idx: Class index (0-based)

    Returns:
        Modified NetworkStruct

    References:
        MATLAB: matlab/src/api/sn/sn_refresh_process_fields.m
    """
    from ..mam import map_exponential, map_erlang, map_hyperexp, map_pie
    from ...constants import ProcessType

    if sn.rates is None or station_idx >= sn.rates.shape[0] or class_idx >= sn.rates.shape[1]:
        return sn

    rate = sn.rates[station_idx, class_idx]
    scv = sn.scv[station_idx, class_idx] if sn.scv is not None else 1.0

    if np.isnan(rate) or rate <= 0 or np.isinf(rate):
        return sn

    mean = 1.0 / rate

    if np.isnan(scv) or abs(scv - 1.0) < 1e-10:
        # Exponential
        MAP = map_exponential(mean)
        n_phases = 1
        proc_type = ProcessType.EXP
    elif scv < 1.0:
        # Erlang: k = ceil(1/scv)
        k = max(1, int(np.ceil(1.0 / scv)))
        MAP = map_erlang(mean, k)
        n_phases = k
        proc_type = ProcessType.ERLANG
    else:
        # Hyperexponential (scv > 1)
        MAP = map_hyperexp(mean, scv)
        if MAP is not None:
            n_phases = 2
            proc_type = ProcessType.HYPEREXP
        else:
            # Fallback to exponential
            MAP = map_exponential(mean)
            n_phases = 1
            proc_type = ProcessType.EXP

    D0 = np.asarray(MAP[0], dtype=float)
    D1 = np.asarray(MAP[1], dtype=float)

    # Update proc (MAP representation)
    sn.proc = _set_nested(sn.proc, station_idx, class_idx, [D0, D1], sn.nstations, sn.nclasses)

    # Update procid
    if sn.procid is None:
        sn.procid = np.empty((sn.nstations, sn.nclasses), dtype=object)
    sn.procid[station_idx, class_idx] = proc_type

    # Update phases
    if sn.phases is None:
        sn.phases = np.ones((sn.nstations, sn.nclasses))
    sn.phases[station_idx, class_idx] = n_phases

    # Update phasessz (integer dtype: state-space slicing indexes with these)
    if sn.phasessz is None:
        sn.phasessz = np.ones((sn.nstations, sn.nclasses), dtype=int)
    elif not np.issubdtype(sn.phasessz.dtype, np.integer):
        sn.phasessz = sn.phasessz.astype(int)
    sn.phasessz[station_idx, class_idx] = max(int(n_phases), 1)

    # Recompute phaseshift for this station
    if sn.phaseshift is None:
        sn.phaseshift = np.zeros((sn.nstations, sn.nclasses + 1), dtype=int)
    elif not np.issubdtype(sn.phaseshift.dtype, np.integer):
        sn.phaseshift = sn.phaseshift.astype(int)
    cum_sum = 0
    sn.phaseshift[station_idx, 0] = 0
    for c in range(sn.nclasses):
        cum_sum += sn.phasessz[station_idx, c]
        if c + 1 < sn.phaseshift.shape[1]:
            sn.phaseshift[station_idx, c + 1] = cum_sum

    # Update mu (rates from -diag(D0))
    mu_vec = -np.diag(D0)
    sn.mu = _set_nested(sn.mu, station_idx, class_idx, mu_vec, sn.nstations, sn.nclasses)

    # Update phi (completion probabilities)
    phi_vec = np.zeros(n_phases)
    for i in range(n_phases):
        d1_row_sum = np.sum(D1[i, :])
        d0_diag = -D0[i, i]
        if d0_diag != 0:
            phi_vec[i] = d1_row_sum / d0_diag
    sn.phi = _set_nested(sn.phi, station_idx, class_idx, phi_vec, sn.nstations, sn.nclasses)

    # Update pie (initial phase distribution of the MAP)
    pie_vec = np.asarray(map_pie(D0, D1), dtype=float).ravel()
    sn.pie = _set_nested(sn.pie, station_idx, class_idx, pie_vec, sn.nstations, sn.nclasses)

    return sn


def sn_rtnodes_to_rtorig(sn: NetworkStruct) -> Tuple[Dict, np.ndarray]:
    """
    Convert node routing matrix to the original routing matrix format.

    Converts the node-level routing matrix to the original
    routing matrix format, excluding class-switching nodes.

    Args:
        sn: Network structure

    Returns:
        Tuple of (rtorigcell, rtorig) where:
            rtorigcell: Dictionary representation {(r,s): ndarray}
            rtorig: Sparse/dense matrix representation

    References:
        MATLAB: matlab/src/api/sn/sn_rtnodes_to_rtorig.m
    """
    K = sn.nclasses
    rtnodes = sn.rtnodes

    if rtnodes is None:
        return {}, np.array([])

    # Find where class-switching nodes start
    csshift = sn.nnodes
    if sn.nodenames is not None:
        for ind in range(sn.nnodes):
            if ind < len(sn.nodenames) and sn.nodenames[ind].startswith('CS_'):
                csshift = ind
                break

    # Build column indices to keep (exclude CS nodes)
    col_to_keep = []
    for ind in range(csshift):
        for k in range(K):
            col_to_keep.append(ind * K + k)

    if len(col_to_keep) == 0:
        return {}, np.array([])

    # Perform stochastic complementation
    rtorig = _dtmc_stochcomp(rtnodes, col_to_keep)

    # Replace NaNs with 0
    rtorig = np.nan_to_num(rtorig, nan=0.0)

    # Build cell representation
    rtorigcell: Dict[Tuple[int, int], np.ndarray] = {}
    for r in range(K):
        for s in range(K):
            rtorigcell[(r, s)] = np.zeros((csshift, csshift))

    for ind in range(csshift):
        if sn.nodetype is not None and ind < len(sn.nodetype) and sn.nodetype[ind] != NodeType.SINK:
            for jnd in range(csshift):
                for r in range(K):
                    for s in range(K):
                        src_idx = ind * K + r
                        dst_idx = jnd * K + s
                        if src_idx < rtorig.shape[0] and dst_idx < rtorig.shape[1]:
                            rtorigcell[(r, s)][ind, jnd] = rtorig[src_idx, dst_idx]

    return rtorigcell, rtorig


def _dtmc_stochcomp(P: np.ndarray, keep_states: List[int]) -> np.ndarray:
    """
    Perform stochastic complementation on a transition matrix.

    Removes transient states by computing the stochastic complement.

    Args:
        P: Transition probability matrix
        keep_states: Indices of states to keep

    Returns:
        Reduced transition probability matrix
    """
    n = P.shape[0]
    keep_set = set(keep_states)
    remove_states = [i for i in range(n) if i not in keep_set]

    if len(remove_states) == 0:
        # Nothing to remove
        return P[np.ix_(keep_states, keep_states)]

    if len(keep_states) == 0:
        return np.array([])

    # see _kb/03-api-layer.md for rationale
    Q_AA = P[np.ix_(keep_states, keep_states)]
    Q_AB = P[np.ix_(keep_states, remove_states)]
    Q_BA = P[np.ix_(remove_states, keep_states)]
    Q_BB = P[np.ix_(remove_states, remove_states)]

    # Stochastic complement: P_A = Q_AA + Q_AB * (I - Q_BB)^(-1) * Q_BA
    I_BB = np.eye(len(remove_states))
    try:
        inv_term = np.linalg.inv(I_BB - Q_BB)
        P_A = Q_AA + Q_AB @ inv_term @ Q_BA
    except np.linalg.LinAlgError:
        # If inversion fails, just use the direct submatrix
        P_A = Q_AA

    return P_A
